#include "ember/separated_ion_phase.hpp"
#include "ember/ion_phase.hpp"
#include "ember/detail/taylor3.hpp"
#include "ember/detail/degenerate_electrons.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/detail/hhe_mixing.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace ember {
namespace {
using Jet=ember::detail::Taylor3<5>;
using Small=ember::detail::Taylor3<2>;
using V4=std::array<double,4>;
using M4=std::array<V4,4>;
constexpr double me=9.1093837015e-28,cc=2.99792458e10,hb=1.054571817e-27,kb=1.380649e-16;
constexpr double ec=4.80320471257e-10;
using ember::detail::exp;using ember::detail::log;using ember::detail::sqrt;
struct Constituent {
 double A,Z,X;std::array<double,3> dX{};bool crystallizable=true;bool frozen=false;
 bool operator==(const Constituent&)const=default;
};
struct Ion {double f,ft,fn,ftt,ftn,fnn;};
thread_local double primitive_spacing=0,electron_spacing=0;
thread_local bool polish_phase_solution=false;
thread_local bool cold_exact_curvature=false;
HelmholtzJet translate(const HelmholtzJet& jet,double dt,double dn) {
 const double tp[]{1,dt,dt*dt/2,dt*dt*dt/6},np[]{1,dn,dn*dn/2,dn*dn*dn/6};
 HelmholtzJet out{};
 for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<4;++j)
  for(unsigned u=0;i+j+u<4;++u)for(unsigned v=0;i+j+u+v<4;++v)
   out[i][j]+=jet[i+u][j+v]*tp[u]*np[v];
 return out;
}
HelmholtzJet raw_ion_jet(double lt,double ln,double A,double Z,bool crystal) {
 auto f=crystal?ion_ocp_solid_jet(lt,ln,A,Z,IonScreening::fitted_screening,false,
                                 HydrogenFreezing::off,true)
               :ion_ocp_liquid_jet(lt,ln,A,Z,IonScreening::fitted_screening,200.);
 for(auto& row:f)for(auto& x:row)x*=A/constants::R_gas;
 return f;
}
// Translate one cubic ion free energy from a fixed log-temperature and
// log-electron-density grid. Pressure and phase equilibrium still converge
// at the requested state; zero spacing retains exact ion evaluations.
HelmholtzJet ion_jet(double lt,double ln,double A,double Z,bool crystal) {
 // Smaller spacings have no useful reuse and can overflow the integer index.
 if(primitive_spacing<1e-8)return raw_ion_jet(lt,ln,A,Z,crystal);
 const auto it=static_cast<std::int64_t>(std::llround(lt/primitive_spacing));
 const auto in=static_cast<std::int64_t>(std::llround(ln/primitive_spacing));
 struct Cache {
  bool valid=false,crystal=false;double A{},Z{},spacing{};
  std::int64_t it{},in{};HelmholtzJet jet{};
 };
 static thread_local std::array<Cache,2048> cache;
 const std::uint64_t h=static_cast<std::uint64_t>(it)*0x9e3779b97f4a7c15ULL
     ^static_cast<std::uint64_t>(in)*0xbf58476d1ce4e5b9ULL
     ^static_cast<std::uint64_t>(A*71+Z*997+(crystal?9917:0));
 auto& e=cache[h%cache.size()];
 const double at=it*primitive_spacing,an=in*primitive_spacing;
 if(!(e.valid&&e.it==it&&e.in==in&&e.A==A&&e.Z==Z&&e.crystal==crystal&&e.spacing==primitive_spacing))
  e={true,crystal,A,Z,primitive_spacing,it,in,raw_ion_jet(at,an,A,Z,crystal)};
 const double dt=lt-at,dn=ln-an;
 return translate(e.jet,dt,dn);
}
Ion ion_response(const HelmholtzJet& f) {
 return {f[0][0],f[1][0],f[0][1],f[2][0],f[1][1],f[0][2]};
}
Jet compose(const HelmholtzJet& f,const Jet& lt,const Jet& ln) {
 const auto dt=lt-lt.value(),dn=ln-ln.value();
 // Bivariate cubic chain rule in Horner form. These are derivatives at
 // this exact point, not interpolation between different physical states.
 return f[0][0]+dt*(f[1][0]+dt*(f[2][0]/2+dt*(f[3][0]/6)))
     +dn*(f[0][1]+dt*(f[1][1]+dt*(f[2][1]/2))
          +dn*(f[0][2]/2+dt*(f[1][2]/2)+dn*(f[0][3]/6)));
}
Jet ion(const Jet& lt,const Jet& ln,double A,double Z,bool crystal) {
 return compose(ion_jet(lt.value(),ln.value(),A,Z,crystal),lt,ln);
}
template<class J> J electron_extra(const J& lt,const J& ln) {
 const auto x=(hb/(me*cc))*exp((ln+std::log(3*std::numbers::pi*std::numbers::pi))/3.);
 const auto rs=exp((std::log(3/(4*std::numbers::pi))-ln)/3)/ember::detail::ioffe::bohr;
 return -(.5*std::numbers::pi*std::numbers::pi*kb/(me*cc*cc))*exp(lt)*sqrt(1+x*x)/(x*x)
    +ember::detail::ioffe::excor7(rs,ember::detail::ioffe::hartree_k/rs*exp(-lt));
}
// Reuse the electron thermal and exchange/correlation potential. The
// zero-temperature degeneracy expression is still evaluated exactly.
HelmholtzJet electron_extra_jet(double lt,double ln) {
 const auto raw=[](double t,double n) {
  const auto value=electron_extra(Small::variable(t,0),Small::variable(n,1));
  HelmholtzJet out{};
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<4;++j)out[i][j]=value.derivative({i,j});
  return out;
 };
 const double spacing=electron_spacing;
 if(spacing<1e-8)return raw(lt,ln);
 const auto it=static_cast<std::int64_t>(std::llround(lt/spacing));
 const auto in=static_cast<std::int64_t>(std::llround(ln/spacing));
 struct Entry {bool valid=false;std::int64_t it{},in{};double spacing{};HelmholtzJet jet{};};
 static thread_local std::array<Entry,2048> entries;
 const auto hash=static_cast<std::uint64_t>(it)*0x9e3779b97f4a7c15ULL ^ static_cast<std::uint64_t>(in)*0xbf58476d1ce4e5b9ULL;
 auto& e=entries[hash%entries.size()];
 const double at=it*spacing,an=in*spacing;
 if(!(e.valid && e.it==it && e.in==in && e.spacing==spacing))e={true,it,in,spacing,raw(at,an)};
 const double dt=lt-at,dn=ln-an;
 return translate(e.jet,dt,dn);
}
struct Electron {double f,P,dP,ft,PT;};
Electron electron(double T,double n) {
 const double x=hb*std::cbrt(3*std::numbers::pi*std::numbers::pi*n)/(me*cc),r=std::sqrt(1+x*x);
 const double P=n*me*cc*cc*detail::degenerate_electron_pressure(x);
 const double f=me*cc*cc/(kb*T)*detail::degenerate_electron_energy(x);
 Electron out{f,P,n*me*cc*cc*x*x/(3*r),-f,0};
 {
  const auto extra=electron_extra_jet(std::log(T),std::log(n));
  const double fn=extra[0][1];
  out.f+=extra[0][0];out.P+=n*kb*T*fn;out.dP+=n*kb*T*(fn+extra[0][2]);
  out.ft+=extra[1][0];out.PT+=n*kb*T*(fn+extra[1][1]);
 }
 return out;
}
template<class J> J electron_potential(const J& lt,const J& ln,bool extra=true) {
 const auto T=exp(lt),x=(hb/(me*cc))*exp((ln+std::log(3*std::numbers::pi*std::numbers::pi))/3.);
 auto f=(me*cc*cc/kb)/T*detail::degenerate_electron_energy(x);
 if(extra)f=f+electron_extra(lt,ln);
 return f;
}
Jet electron(const Jet& lt,const Jet& ln) {
 // Electron free energy has only two independent inputs. Form its exact
 // derivatives in that small space, then apply the material chain rule.
 const bool exact=electron_spacing<1e-8;
 const auto value=electron_potential(Small::variable(lt.value(),0),Small::variable(ln.value(),1),exact);
 HelmholtzJet f{};
 for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)f[i][j]=value.derivative({i,j});
 if(!exact) {
  const auto extra=electron_extra_jet(lt.value(),ln.value());
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<4;++j)f[i][j]+=extra[i][j];
 }
 return compose(f,lt,ln);
}
V4 linear(M4 a,V4 b) {
 for(unsigned j=0;j<4;++j) {
  unsigned p=j;for(unsigned k=j+1;k<4;++k)if(std::abs(a[k][j])>std::abs(a[p][j]))p=k;
  if(!(std::abs(a[p][j])>1e-20))throw std::runtime_error("singular phase response");
  std::swap(a[p],a[j]);std::swap(b[p],b[j]);
  for(unsigned k=j+1;k<4;++k){const double w=a[k][j]/a[j][j];for(unsigned m=j;m<4;++m)a[k][m]-=w*a[j][m];b[k]-=w*b[j];}
 }
 V4 x{};for(int j=3;j>=0;--j){double y=b[j];for(int k=j+1;k<4;++k)y-=a[j][k]*x[k];x[j]=y/a[j][j];}return x;
}
double norm(const V4& a){double n=0;for(double x:a)n=std::max(n,std::abs(x));return n;}
struct Face {Ion liquid{},solid{};HelmholtzJet liquid_jet{},solid_jet{};Electron es{};double ns{},dns_dp{},dns_dT{},l{},lT{};V4 dl{};bool candidate{},active{};double margin{};};
struct CrystalGuess {
 bool valid{};double A{},Z{},lt{},lp{},ln{},dln_dp{},dln_dT{};
};
struct Evaluation {V4 residual{},temperature{};M4 matrix{};std::vector<Face> faces;double P{},nl{},v{},Pl{};};
struct Calculation {
 double T,nb,Ye;std::vector<Constituent> species;std::vector<double> a;double minimum_log_v{};
 Calculation(double t,double rho,std::vector<Constituent> s):T(t),species(std::move(s)) {
  Ye=0;for(auto e:species)Ye+=e.Z*e.X/e.A;nb=rho*Ye/ember::constants::amu;
  double retained=0;const double ge=ec*ec*std::cbrt(4*std::numbers::pi*nb/3)/(kb*T);
  for(auto e:species){a.push_back(e.Z*e.X/e.A/Ye);if(!e.frozen&&!(e.crystallizable&&ge*std::pow(e.Z,5./3)>=85&&e.A>3&&a.back()>1e-12))retained+=a.back();}
  if(!(retained>0))throw std::domain_error("phase approximation requires a retained liquid component");
 minimum_log_v=std::log(retained);
 }
 V4 liquid_guess()const {
  const double ln=std::log(nb),lt=std::log(T);
  double P=electron(T,nb).P,s=0;
  for(std::size_t i=0;i<species.size();++i) {
   const auto& e=species[i];s+=a[i]/e.Z;
   P+=nb*kb*T*a[i]/e.Z*ion_jet(lt,ln,e.A,e.Z,false)[0][1];
  }
  if(!(P>0))throw std::domain_error("homogeneous liquid pressure");
  return {ln,std::log(P),0,s};
 }
 Evaluation evaluate(const V4& q)const {
  // Pure-crystal density depends only on its species, T and pressure. Reuse
  // a nearby solution as a Newton guess, then check the current pressure
  // equation at the original tolerance. Never reuse a physical result.
  static thread_local std::array<CrystalGuess,3+gs98_metals.size()> crystal_guesses;
  Evaluation o;o.faces.resize(species.size());o.nl=std::exp(q[0]);o.P=std::exp(q[1]);o.v=std::exp(q[2]);
  const double lt=std::log(T),ge=ec*ec*std::cbrt(4*std::numbers::pi*nb/3)/(kb*T);
  const auto el=electron(T,o.nl);double ion_pressure=0,volume=o.v/o.nl;V4 dpressure{},dvolume{};
  double pT=el.PT,vT=0;
  dpressure[0]=el.dP;dvolume[0]=-o.v/o.nl;dvolume[2]=o.v/o.nl;
  for(std::size_t i=0;i<species.size();++i) {
   auto& f=o.faces[i];const auto e=species[i];
   f.liquid_jet=ion_jet(lt,q[0],e.A,e.Z,false);f.liquid=ion_response(f.liquid_jet);
   f.candidate=e.frozen||(e.crystallizable&&ge*std::pow(e.Z,5./3)>=85&&e.A>3&&a[i]>1e-12);
   f.ns=o.nl;
   if(f.candidate) {
    auto& last=crystal_guesses[i];double ln=std::log(nb);
    const bool nearby=last.valid && last.A==e.A && last.Z==e.Z
        && std::abs(lt-last.lt)<.02 && std::abs(q[1]-last.lp)<.02;
    if(nearby)ln=last.ln+last.dln_dT*(lt-last.lt)+last.dln_dp*(q[1]-last.lp);
    const auto solve_pressure=[&](double seed) {
     for(unsigned pass=0;pass<20;++pass) {
      f.ns=std::exp(seed);f.solid_jet=ion_jet(lt,seed,e.A,e.Z,true);
      f.solid=ion_response(f.solid_jet);f.es=electron(T,f.ns);
      const double ps=f.es.P+f.ns*kb*T/e.Z*f.solid.fn,dp=f.es.dP+f.ns*kb*T/e.Z*(f.solid.fn+f.solid.fnn);
      const double ds=(ps-o.P)/dp;
      f.dns_dp=o.P/dp;f.dns_dT=-(f.es.PT+f.ns*kb*T/e.Z*(f.solid.fn+f.solid.ftn))/dp;
      // Resolve the small liquid/crystal density difference. A looser
      // pressure residual becomes a much larger error in phase amount.
      if(std::abs(ds)<2e-14)return true;
      seed-=std::clamp(ds,-.15,.15);
     }
     return false;
    };
    bool done=solve_pressure(ln);
    if(!done && nearby)done=solve_pressure(std::log(nb));
    if(!done)throw std::runtime_error("pure crystal pressure solve");
    last={true,e.A,e.Z,lt,q[1],std::log(f.ns),f.dns_dp,f.dns_dT};
    const double gs=f.solid.f+e.Z*(f.es.f+o.P/(f.ns*kb*T));
    const double delta=gs-f.liquid.f-e.Z*(el.f+o.P/(o.nl*kb*T));
    const double saturation=delta-1+e.Z*q[3];
    f.margin=saturation-(std::log(a[i])-q[2]);
    f.active=e.frozen||f.margin<0;
    if(e.frozen)f.l=0;
    else if(f.active) {
     f.l=std::exp(saturation);
     f.dl[0]=f.l*(-f.liquid.fn-e.Z*(el.P-o.P)/(o.nl*kb*T));
     f.dl[1]=f.l*e.Z*o.P/(kb*T)*(1/f.ns-1/o.nl);
     f.dl[3]=f.l*e.Z;
     const double deltaT=f.solid.ft-f.liquid.ft+e.Z*(f.es.ft-el.ft)-e.Z*o.P/(kb*T)*(1/f.ns-1/o.nl);
     f.lT=f.l*deltaT;
    }
   }
   if(!f.active){f.l=a[i]/o.v;f.dl[2]=-f.l;}
   const double b=o.v*f.l,solid=a[i]-b;
   o.residual[0]+=f.l;o.residual[1]+=f.l/e.Z;
   ion_pressure+=f.l/e.Z*f.liquid.fn;volume+=solid/f.ns;
   pT+=o.nl*kb*T/e.Z*(f.l*(f.liquid.fn+f.liquid.ftn)+f.lT*f.liquid.fn);
   vT-=o.v*f.lT/f.ns+solid/f.ns*f.dns_dT;
   o.temperature[0]+=f.lT;o.temperature[1]+=f.lT/e.Z;
   for(unsigned j=0;j<4;++j) {
    o.matrix[0][j]+=f.dl[j];o.matrix[1][j]+=f.dl[j]/e.Z;
    dpressure[j]+=o.nl*kb*T/e.Z*f.dl[j]*f.liquid.fn;
    dvolume[j]-=(o.v*f.dl[j]+(j==2?b:0))/f.ns;
   }
   dpressure[0]+=o.nl*kb*T/e.Z*f.l*(f.liquid.fn+f.liquid.fnn);
   dvolume[1]-=solid/f.ns*f.dns_dp;
  }
  o.Pl=el.P+o.nl*kb*T*ion_pressure;
  if(!(o.Pl>0))throw std::domain_error("nonpositive liquid pressure");
  o.residual[0]-=1;o.residual[1]-=q[3];o.residual[2]=std::log(o.Pl/o.P);o.residual[3]=nb*volume-1;
  o.matrix[1][3]-=1;
  for(unsigned j=0;j<4;++j){o.matrix[2][j]=dpressure[j]/o.Pl-(j==1?1:0);o.matrix[3][j]=nb*dvolume[j];}
  o.temperature[2]=pT/o.Pl;o.temperature[3]=nb*vT;
  return o;
 }
 std::pair<V4,Evaluation> solve(V4 q)const {
  auto f=evaluate(q);
  for(unsigned pass=0;pass<60;++pass) {
   const double error=norm(f.residual);
   auto b=f.residual;for(auto& x:b)x=-x;const auto step=linear(f.matrix,b);
   // The volume equation is poorly conditioned near helium freezing.
   // Its small residual alone does not resolve the liquid fraction.
   if(error<2e-10 && std::abs(f.residual[2])<1e-13
       && std::abs(f.residual[3])<1e-13 && norm(step)<1e-8) {
    // Polish with the already computed Newton step. At cold T the thermal energy is ~1e-10 of E;
    // a converged state wandering by |step| ~1e-8 with its guess becomes visible noise in E and cv.
    if(polish_phase_solution) {
     V4 trial=q;for(unsigned j=0;j<4;++j)trial[j]+=step[j];
     try {auto next=evaluate(trial);if(norm(next.residual)<=2e-10){q=trial;f=std::move(next);}}catch(const std::exception&){}
    }
    return {q,f};
   }
   bool accepted=false;
   for(double alpha=1;alpha>1e-7;alpha*=.5) {
    V4 trial=q;for(unsigned j=0;j<4;++j)trial[j]+=alpha*step[j];
    if(trial[2]>1e-12||trial[2]<minimum_log_v-.01||trial[3]<0||trial[3]>1.01||std::abs(trial[0]-std::log(nb))>.5)continue;
    try {
     auto next=evaluate(trial);
     if(norm(next.residual)<error){q=trial;f=std::move(next);accepted=true;break;}
    }catch(const std::exception&){}
   }
   if(!accepted) {
    // v2 (solar-grid-v2-dec07): a solve that can no longer reduce a residual already below 5e-9 has
    // stalled at round-off, not failed; keep it. Otherwise say how far off it was.
    if(error<5e-9)return {q,f};
    char v2m[160];std::snprintf(v2m,sizeof v2m,"phase Newton line search (residual %.3g after %u passes, T=%.4g K, nb=%.4g)",error,pass,T,nb);
    throw std::runtime_error(v2m);
   }
  }
  throw std::runtime_error("phase Newton iteration limit");
 }
 // One complete phase branch: the free-energy correction as a material jet,
 // with the accurate directly formed first derivatives kept separately.
 struct Branch {SeparatedIonPhase value{};Jet raw{};Jet solid{};double dT{},dR{},dTT{};};
 SeparatedIonPhase response(V4& guess)const {return branch(guess).value;}
 Branch branch(V4& guess)const {
  std::pair<V4,Evaluation> solved;
  bool ready=false;
  if(guess[1]!=0) {
   guess[2]=std::clamp(guess[2],minimum_log_v,0.);
   try {solved=solve(guess);ready=true;}
   catch(const std::runtime_error&){}
   catch(const std::domain_error&){}
  }
  try {if(!ready)solved=solve(liquid_guess());}
  catch(const std::runtime_error&) {
   // A cold all-liquid guess can lie outside the Newton basin after most
   // helium has frozen. Continue equilibrium from a warmer liquid instead.
   const double rho=nb*ember::constants::amu/Ye;
   double t=std::max(T,2e6);
   Calculation warm(t,rho,species);auto q=warm.solve(warm.liquid_guess()).first;
   double interval=.15;unsigned attempts=0;
   while(t>T) {
    if(++attempts>160)throw std::runtime_error("phase continuation limit");
    const double next=std::max(T,t*std::exp(-interval));
    try {
     Calculation step(next,rho,species);q=step.solve(q).first;t=next;
     interval=std::min(.15,1.5*interval);
    }catch(const std::exception&) {
     interval*=.5;if(interval<1e-5)throw std::runtime_error("phase continuation step underflow");
    }
   }
   solved=solve(q);
  }
  auto [q,f]=solved;
  guess=q;
  if(std::none_of(f.faces.begin(),f.faces.end(),[](const Face& face){return face.active;})) {
   Branch liquid;liquid.value.liquid_fraction.fill(1.);return liquid;
  }
  std::array<Jet,4> qj;for(unsigned j=0;j<4;++j)qj[j]=Jet(q[j]);
  Jet ye(Ye);std::vector<Jet> x,a_j;
  for(auto e:species){Jet v(e.X);for(unsigned p=0;p<3;++p)v.c[Jet::layout.lookup[1u<<(2*(p+2))]]=e.dX[p];x.push_back(v);}
  ye=Jet(0);for(std::size_t i=0;i<x.size();++i)ye=ye+x[i]*(species[i].Z/species[i].A);
  for(std::size_t i=0;i<x.size();++i)a_j.push_back(x[i]*(species[i].Z/species[i].A)/ye);
  const auto lt=Jet::variable(std::log(T),0),lr=Jet::variable(std::log(nb*ember::constants::amu/Ye),1);
  const auto lnb=lr+log(ye/ember::constants::amu);
  std::array<V4,5> dq{};
  for(unsigned p=0;p<5;++p) {
   V4 derivative{};const unsigned k=Jet::layout.lookup[1u<<(2*p)];
   if(p==0)derivative=f.temperature;
   else {
    derivative[3]=lnb.c[k];
    for(std::size_t i=0;i<species.size();++i){const auto& face=f.faces[i];const double da=a_j[i].c[k],z=species[i].Z;
     if(!face.active) {
      derivative[0]+=da/f.v;derivative[1]+=da/(f.v*z);
      derivative[2]+=f.nl*kb*T/f.Pl*(da/f.v)/z*face.liquid.fn;
     } else derivative[3]+=nb*da/face.ns;
    }
   }
   for(auto& v:derivative)v=-v;dq[p]=linear(f.matrix,derivative);
   for(unsigned j=0;j<4;++j)qj[j].c[k]=dq[p][j];
  }
  const auto tj=exp(lt),nbj=exp(lnb),nl=exp(qj[0]),P=exp(qj[1]),v=exp(qj[2]);
  const auto el=electron(lt,qj[0]),eh=electron(lt,lnb);
  Jet correction=v*(el-eh),volume=v/nl,liquid_charge(0),solid_mass(0);
  // At equilibrium the envelope theorem gives the internal energy directly
  // from the phase amounts and their fixed-density thermal derivatives.
  // Differentiating the solved phase coordinates instead adds the small
  // equilibrium residual times dn/dT, which is large at helium freezing.
  const auto el_fixed=electron(T,f.nl),eh_fixed=electron(T,nb);
  double energy_slope=f.v*(el_fixed.ft-eh_fixed.ft);
  // Direct fixed-phase curvature in ln T. Far below melting the phase response to T vanishes, while
  // the Lagrangian jet's second derivative carries solver-residual noise comparable to the small cv.
  const auto electron_curvature=[&](double n) {
   const double x=hb*std::cbrt(3*std::numbers::pi*std::numbers::pi*n)/(me*cc);
   return me*cc*cc/(kb*T)*detail::degenerate_electron_energy(x)+electron_extra_jet(std::log(T),std::log(n))[2][0];
  };
  const double eh_tt=electron_curvature(nb);
  double energy_curvature=f.v*(electron_curvature(f.nl)-eh_tt);
  double homogeneous_pressure=eh_fixed.P;
  SeparatedIonPhase result;result.liquid_fraction.fill(1.);
  for(std::size_t i=0;i<species.size();++i) {
   const auto e=species[i];const auto& face=f.faces[i];
   // The accepted pressure evaluation already formed these derivatives at
   // the final liquid and crystal densities. Apply their material chain
   // rule without evaluating the same ion potential again.
   const auto fl=compose(face.liquid_jet,lt,qj[0]);
   const auto fh=ion(lt,lnb,e.A,e.Z,false);
   const double fh_T=fh.derivative({1,0,0,0,0});
   homogeneous_pressure+=nb*kb*T*a[i]/e.Z*fh.derivative({0,1,0,0,0});
   const double b_fixed=f.v*face.l,amount_fixed=a[i]-b_fixed;
   energy_slope+=b_fixed/e.Z*(face.liquid.ft-fh_T);
   // Exact ion potentials here: a cubic translation has a relative error ~h^2 in this curvature,
   // far above the small thermal part once the potential is ~1/T.
   if(cold_exact_curvature) {
    const double fh_TT=raw_ion_jet(std::log(T),std::log(nb),e.A,e.Z,false)[2][0];
    energy_curvature+=b_fixed/e.Z*(raw_ion_jet(std::log(T),q[0],e.A,e.Z,false)[2][0]-fh_TT);
    if(face.active)energy_curvature+=amount_fixed*((electron_curvature(face.ns)-eh_tt)+(raw_ion_jet(std::log(T),std::log(face.ns),e.A,e.Z,true)[2][0]-fh_TT)/e.Z);
   }
   if(face.active)energy_slope+=amount_fixed*((face.es.ft-eh_fixed.ft)+(face.solid.ft-fh_T)/e.Z);
   Jet b=a_j[i];
   if(face.active) {
    Jet lns(std::log(face.ns));
    for(unsigned p=0;p<5;++p)lns.c[Jet::layout.lookup[1u<<(2*p)]]=face.dns_dp*dq[p][1]+(p==0?face.dns_dT:0);
    const auto ns=exp(lns),es=electron(lt,lns);
    const auto fs=compose(face.solid_jet,lt,lns);
    const auto gs=fs+e.Z*(es+P/(ns*tj*kb));
    // Far below its melting point a crystal's liquid solute underflows: same algebra as frozen.
    const bool no_solute=e.frozen||face.l<1e-250;
    if(no_solute)b=Jet(0);
    else b=v*exp(gs-fl-e.Z*(el+P/(nl*tj*kb))-1+e.Z*qj[3]);
    const auto amount=a_j[i]-b;
    correction=correction+amount*((es-eh)+(fs-fh)/e.Z);
    if(no_solute)correction=correction-a_j[i]/e.Z*log(a_j[i]);
    else correction=correction+(b-a_j[i])/e.Z*log(a_j[i])+b/e.Z*log(b/(v*a_j[i]));
    volume=volume+amount/ns;
    const auto frozen=no_solute?Jet(1.):Jet(1-b/a_j[i]);
    solid_mass=solid_mass+x[i]*frozen;
    result.liquid_fraction[i]=1-frozen.value();
   }
   else correction=correction-a_j[i]/e.Z*qj[2];
   correction=correction+b/e.Z*(fl-fh);
   liquid_charge=liquid_charge+b;
  }
  // Constrained free energy. The volume term vanishes at the solution; its
  // multiplier cancels spurious derivatives normal to the constraint surface.
  // Stationarity means first responses of the unknowns suffice through third
  // derivatives of this Lagrangian (higher responses multiply zero gradients).
  correction=correction+P/(tj*kb)*(volume-1/nbj)
    +(el-eh+P/(nl*tj*kb)-qj[3])*(liquid_charge-v);
  Branch out;out.raw=ye*correction*constants::R_gas;out.solid=solid_mass;
  result.correction=detail::hhe_mixing::jets(out.raw);
  result.correction[0][1][0]=out.dT=Ye*constants::R_gas*energy_slope;
  out.dTT=Ye*constants::R_gas*energy_curvature;
  // The equilibrium multiplier is the common phase pressure. Forming it
  // directly avoids the same residual amplification in the density response.
  result.correction[0][0][1]=out.dR=(f.P-homogeneous_pressure)/(nb*constants::amu/Ye*T);
  result.solid[0]=solid_mass.value();
  for(unsigned p=0;p<5;++p)result.solid[p+1]=solid_mass.c[Jet::layout.lookup[1u<<(2*p)]];
  out.value=result;
  return out;
 }
};
}

double separated_ion_phase_minimum_T=1e5;
void validate_separated_ion_phase(double T,double rho,const Composition& c) {
 if(!(std::isfinite(T) && T>=separated_ion_phase_minimum_T && T<=5e6 && std::isfinite(rho) && rho>=2e4 && rho<=6e4))
  throw std::domain_error("separated ion phase: outside assessed temperature/density range");
 if(c.basis!=AbundanceBasis::baryon_mass || c.metal_inventory!=MetalInventory::gs98 || c[Species::H2]!=0
    // v2 (solar-grid-v2-dec07): trace hydrogen to 1e-4 (assessed to 1e-5). The 0.10 Msun Z=0.0165 core
    // freezes out with H=1.002e-5 and stopped here at 2422 K.
    || !(c.h1()<=1e-4 && c.X[1]<=1e-3 && c.h1()+c.X[1]>0 && c.Z()<=.9 && c.X[2]>0)
    || std::abs(c.sum()-1)>1e-8) {
  std::ostringstream message;
  message<<std::setprecision(4)<<"separated ion phase: unsupported composition (T="<<T
      <<", rho="<<rho<<", H="<<c.h1()<<", He3="<<c.X[1]<<", He4="<<c.X[2]
      <<", H2="<<c[Species::H2]<<", Z="<<c.Z()<<", sum="<<c.sum()<<')';
  throw std::domain_error(message.str());
 }
 for(double x:c.X)if(!(std::isfinite(x)&&x>=0))throw std::domain_error("separated ion phase: invalid abundance");
 if(c.inert_group_shares) {
  double sum=0;
  for(double f:*c.inert_group_shares){
   if(!(std::isfinite(f)&&f>=0))throw std::domain_error("separated ion phase: invalid group share");
   sum+=f;
  }
  if(std::abs(sum-1)>1e-8)throw std::domain_error("separated ion phase: group shares do not sum to one");
 }
}
SeparatedIonPhase separated_ion_phase(double T,double rho,const Composition& c,double spacing,double electron_grid,double helium_impurity,double helium_width,double helium_tm_match) {
 if(!(helium_width>=0&&helium_width<=.05))throw std::domain_error("separated ion phase: helium width must lie in [0,0.05]");
 if(!(helium_impurity>=0&&helium_impurity<.1))throw std::domain_error("separated ion phase: helium impurity must lie in [0,0.1)");
 if(!(spacing>=0&&spacing<=1e-3))throw std::domain_error("separated ion phase: ion spacing must lie in [0,1e-3]");
 if(!(electron_grid>=0&&electron_grid<=2.5e-4))throw std::domain_error("separated ion phase: electron spacing must lie in [0,2.5e-4]");
 struct Restore {double ions,electrons;~Restore(){primitive_spacing=ions;electron_spacing=electrons;}} restore{primitive_spacing,electron_spacing};
 primitive_spacing=spacing;electron_spacing=electron_grid;
 polish_phase_solution=helium_width>0;
 validate_separated_ion_phase(T,rho,c);
 std::vector<Constituent> species{{1,1,c.h1(),{1,0,0}}, {3,2,c.X[1],{0,1,0}},
                                  {4,2,c.X[2],{-1,-1,-1}}};
 for(std::size_t i=0;i<gs98_metals.size();++i){const auto& e=gs98_metals[i];const double f=c.metal_species_fraction(i);
  species.push_back({e.mass_number,e.charge,c.Z()*f,{0,0,f}});}
 // A fixed share of He4 never enters the pure crystal. It remains an ideal
 // liquid solute, broadening the otherwise nearly pure-substance melting of He4
 // from width ~y(H+He3) to ~y in ln T. This is the free energy of a defined
 // mixture, so all derivatives stay consistent. Appended after the GS98 metals
 // so the liquid_fraction index order is unchanged.
 const auto split_helium=[&](std::vector<Constituent>& list,double y,bool frozen) {
  list[2].X=c.X[2]*(1-y);for(auto& d:list[2].dX)d=-(1-y);list[2].frozen=frozen;
  if(y>0)list.push_back({4,2,c.X[2]*y,{-y,-y,-y},false});
 };
 auto frozen_species=species;
 if(helium_width>0) {
  species[2].crystallizable=false;
  split_helium(frozen_species,helium_impurity,true);
 } else if(helium_impurity>0)split_helium(species,helium_impurity,false);
 // Material derivatives and transport request the same state independently.
 // Reuse only exactly identical inputs, including the composition responses;
 // a hash collision is a miss. No EOS addresses or approximate state keys.
 struct Entry {
  bool valid=false;std::uint64_t hash{};double T{},rho{},spacing{},electron_grid{};
  std::vector<Constituent> species;SeparatedIonPhase value;V4 equilibrium{},frozen_equilibrium{};double width{},impurity{},match{};
 };
 static thread_local std::array<Entry,512> cache;
 static thread_local std::array<std::size_t,64> recent{};
 static thread_local std::size_t next=0,filled=0;
 std::uint64_t hash=0;
 const auto add=[&](double x) {
  auto b=std::bit_cast<std::uint64_t>(x);
  b=(b^(b>>30))*0xbf58476d1ce4e5b9ULL;
  b=(b^(b>>27))*0x94d049bb133111ebULL;b^=b>>31;
  hash^=b+0x9e3779b97f4a7c15ULL+(hash<<6)+(hash>>2);
 };
 add(T);add(rho);add(spacing);add(electron_grid);add(helium_width);add(helium_impurity);add(helium_tm_match);
 for(const auto& s:species){add(s.X);for(double v:s.dX)add(v);}
 auto& entry=cache[hash%cache.size()];
 if(entry.valid && entry.hash==hash && entry.T==T && entry.rho==rho && entry.spacing==spacing && entry.electron_grid==electron_grid && entry.species==species && entry.width==helium_width && entry.impurity==helium_impurity && entry.match==helium_tm_match)
  return entry.value;
 // A nearby equilibrium is only a Newton starting point. Current pressure,
 // volume and species equations must pass the unchanged convergence test;
 // failure retries the ordinary liquid guess and continuation.
 V4 guess{},frozen_guess{};double best=1.;
 for(std::size_t k=0;k<filled;++k) {
  const auto& e=cache[recent[k]];
  // The analytic all-liquid guess is already exact when no crystal is present.
  if(!e.valid || e.value.solid[0]==0 || e.width!=helium_width || e.impurity!=helium_impurity)continue;
  double distance=std::max(std::abs(e.T/T-1)/.02,std::abs(e.rho/rho-1)/.02);
  if(distance>=best)continue;
  for(std::size_t i=0;i<species.size() && distance<best;++i)
   distance=std::max(distance,std::abs(e.species[i].X-species[i].X)
       /(.01*std::max(e.species[i].X,species[i].X)+1e-12));
  if(distance<best){best=distance;guess=e.equilibrium;frozen_guess=e.frozen_equilibrium;}
 }
 SeparatedIonPhase value;
 // The pure-crystal fit is only a physical comparison branch at strong coupling; the
 // equilibrium model already uses this same Gamma>=85 admission for crystals.
 const double ye_all=[&]{double y=0;for(const auto& e:species)y+=e.Z*e.X/e.A;return y;}();
 const double helium_gamma=ec*ec*std::cbrt(4*std::numbers::pi*rho*ye_all/ember::constants::amu/3)/(kb*T)*std::pow(2.,5./3);
 if(helium_width==0 || helium_gamma<85)value=Calculation(T,rho,species).response(guess);
 else {
  // He4 in the metal-crystal equilibrium either as liquid (A) or as pure crystal (B). The
  // canonical two-state free energy F=-W ln(exp(-FA/W)+exp(-FB/W)), W=width*R*X4/4 (width
  // in kT per He4 ion), is C-infinity through their crossing. Its logistic width in ln T
  // is width/s_fusion, and the latent heat is the full difference of the two branches.
  // Crystal free-energy offset (constant in T at fixed composition and rho, so it adds entropy
  // only) matching this model's He melting curve to the envelope mixture model where the two
  // join (rho<=3e4): lnTm(envelope/core)=0.0352+1.88Z, entropy of fusion 0.84 k per ion. It fades
  // over 3e4<rho<4e4. Without it the weighted free energy has d(weight)/drho*(S_core-S_env)
  // between the curves, a spurious negative dP/dT. Both offsets lie inside the Tm uncertainty.
  Jet match(0.);
  if(helium_tm_match>0) {
   using ember::detail::log;
   const Jet lr=Jet::variable(std::log(rho),1);
   Jet z(c.Z());z.c[Jet::layout.lookup[1u<<(2*4)]]=1;
   const double lo=std::log(3e4),hi=std::log(4e4);
   Jet ramp(1.);
   // v2 (solar-grid-v2-dec07): no fade. The 3e4-4e4 fade put a density-dependent melting shift
   // (0.035+1.88 Z in ln Tm) across the shell where the 0.10 Msun core freezes; the offset now
   // applies at every density, a uniform Tm shift inside the Tm uncertainty.
   (void)lr;(void)lo;(void)hi;
   Jet x4m(c.X[2]);for(unsigned p=2;p<5;++p)x4m.c[Jet::layout.lookup[1u<<(2*p)]]=-1;
   match=x4m*(ember::constants::R_gas/4.)*(-helium_tm_match*.84)*ramp*(.0352+z*1.88);
  }
  const double match_per_ion=c.X[2]>0?match.value()/(c.X[2]*ember::constants::R_gas/4.):0.;
  const Calculation liquid(T,rho,species);
  // Deep in the crystal the liquid branch carries no weight (Gamma_He=175 melts; here the
  // Boltzmann factor is below e^-300): only the frozen branch is solved, and the liquid
  // reference fit then cancels from all He and metal crystal terms.
  if(helium_gamma>400) {
   cold_exact_curvature=true;
   struct Reset{~Reset(){cold_exact_curvature=false;}} reset;
   Calculation frozen(T,rho,frozen_species);
   if(frozen_guess[1]==0) {
    const auto start=liquid.liquid_guess();
    frozen_guess=V4{start[0],start[1],frozen.minimum_log_v,.5};
   }
   Calculation::Branch B;
   try {B=frozen.branch(frozen_guess);}
   catch(const std::exception&) {
    const auto start=liquid.liquid_guess();
    frozen_guess=V4{start[0],start[1],frozen.minimum_log_v,.5};
    B=frozen.branch(frozen_guess);
   }
   B.raw=B.raw+match;B.dR+=match.derivative({0,1,0,0,0});
   B.value.correction=detail::hhe_mixing::jets(B.raw);
   B.value.correction[0][1][0]=B.dT;B.value.correction[0][0][1]=B.dR;B.value.correction[0][2][0]=B.dTT;
   entry={true,hash,T,rho,spacing,electron_grid,std::move(species),B.value,guess,frozen_guess,helium_width,helium_impurity,helium_tm_match};
   recent[next]=hash%cache.size();next=(next+1)%recent.size();filled=std::min(filled+1,recent.size());
   return B.value;
  }
  const auto A=liquid.branch(guess);
  // Mu(He4 crystal)-mu(He4 liquid) in kT per ion at the He-liquid equilibrium: skip the
  // frozen branch where it carries no weight (and is not a physical state to solve).
  auto probe_species=species;probe_species[2].crystallizable=true;
  Calculation probe(T,rho,probe_species);
  const double helium_margin=probe.evaluate(guess).faces[2].margin;
  if(helium_margin+match_per_ion>30*helium_width) {
   entry={true,hash,T,rho,spacing,electron_grid,std::move(species),A.value,guess,frozen_guess,helium_width,helium_impurity,helium_tm_match};
   recent[next]=hash%cache.size();next=(next+1)%recent.size();filled=std::min(filled+1,recent.size());
   return A.value;
  }
  if(frozen_guess[1]==0)frozen_guess={guess[0],guess[1],0,.5};
  Calculation frozen(T,rho,frozen_species);
  if(frozen_guess[2]==0)frozen_guess[2]=frozen.minimum_log_v;
  Calculation::Branch B;
  const auto fresh=[&]{return V4{guess[0],guess[1],frozen.minimum_log_v,.5};};
  // Solved-state continuation from a colder temperature if nearby and fresh guesses fail.
  const auto continued=[&]() {
   for(int k=1;k<=24;++k) {
    double t=T*(1-.002*k);V4 q=fresh();
    try {Calculation(t,rho,frozen_species).solve(q);}catch(const std::exception&){continue;}
    q=Calculation(t,rho,frozen_species).solve(q).first;
    double interval=.002;
    while(t<T) {
     const double next=std::min(T,t*(1+interval));
     try {q=Calculation(next,rho,frozen_species).solve(q).first;t=next;interval=std::min(.01,1.5*interval);}
     catch(const std::exception&) {interval*=.5;if(interval<1e-7)throw std::runtime_error("frozen branch continuation underflow");}
    }
    return q;
   }
   throw std::runtime_error("frozen branch continuation start");
  };
  try {
   try {B=frozen.branch(frozen_guess);}
   catch(const std::exception&) {
    try {frozen_guess=fresh();B=frozen.branch(frozen_guess);}
    catch(const std::exception&) {frozen_guess=continued();B=frozen.branch(frozen_guess);}
   }
  }
  catch(const std::exception& failure) {
   std::fprintf(stderr,"frozen branch failure: %s T=%.17g rho=%.17g X=%.17g He3=%.17g He4=%.17g Z=%.17g margin=%.4g\n",failure.what(),T,rho,c.h1(),c.X[1],c.X[2],c.Z(),helium_margin);
   throw;
  }
  B.raw=B.raw+match;B.dR+=match.derivative({0,1,0,0,0});
  B.value.correction=detail::hhe_mixing::jets(B.raw);
  B.value.correction[0][1][0]=B.dT;B.value.correction[0][0][1]=B.dR;
  Jet x4(c.X[2]);for(unsigned p=2;p<5;++p)x4.c[Jet::layout.lookup[1u<<(2*p)]]=-1;
  const Jet W=x4*(helium_width*ember::constants::R_gas/4.);
  const Jet D=(B.raw-A.raw)/W;
  const double d=D.value();
  const auto& chosen=d>0?A:B;
  value=chosen.value;
  if(std::abs(d)<36) {
   using ember::detail::log;using ember::detail::exp;
   const Jet blended=A.raw-W*log(1+exp(-D));
   const Jet share=1/(1+exp(D));
   const Jet solid=A.solid+(B.solid-A.solid)*share;
   value.correction=detail::hhe_mixing::jets(blended);
   const double pB=share.value(),pA=1-pB;
   value.correction[0][1][0]=pA*A.dT+pB*B.dT;
   value.correction[0][0][1]=pA*A.dR+pB*B.dR;
   value.solid[0]=solid.value();
   for(unsigned p=0;p<5;++p)value.solid[p+1]=solid.c[Jet::layout.lookup[1u<<(2*p)]];
  }
 }
 entry={true,hash,T,rho,spacing,electron_grid,std::move(species),value,guess,frozen_guess,helium_width,helium_impurity,helium_tm_match};
 recent[next]=hash%cache.size();next=(next+1)%recent.size();filled=std::min(filled+1,recent.size());
 return value;
}
} // namespace ember

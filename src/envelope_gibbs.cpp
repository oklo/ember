#include <cmath>
#include <array>
#include <unordered_map>
#include "ember/ion_phase.hpp"
#include "ember/envelope_gibbs.hpp"
#include "ember/constants.hpp"
#include "ember/cold_helium_base.hpp"
#include "jet2.hpp"
#include <algorithm>
#include <fstream>
#include <limits>
#include <sstream>
#include <iomanip>

namespace ember {
double envelope_quantum_band_low=6e13;
namespace {
using J=detail::Jet2;
void require(bool ok,const char* why) {
  if(!ok)throw std::domain_error(std::string("Gibbs envelope: ")+why);
}
class Potential {
  std::vector<double> t_,p_,coeff_,source_t_,source_p_;
  std::vector<int> support_;
  std::string source_;
  int degree_{};
  std::size_t nt_{},np_{};
  static std::pair<std::size_t,std::vector<J>> basis(const std::vector<double>& axis,int k,const J& x) {
    const std::size_t n=axis.size()-k-1;
    require(x.value>=axis[k] && x.value<=axis[n],"outside potential axes");
    const auto span=std::min(static_cast<std::size_t>(std::upper_bound(axis.begin(),axis.end(),x.value)-axis.begin()-1),n-1);
    std::vector<J> values(k+1),left(k+1),right(k+1);values[0]=1.;
    for(int j=1;j<=k;++j) {
      left[j]=x-axis[span+1-j];right[j]=axis[span+j]-x;J saved;
      for(int r=0;r<j;++r) {
        const J term=values[r]/(right[r+1]+left[j-r]);
        values[r]=saved+right[r+1]*term;saved=left[j-r]*term;
      }
      values[j]=saved;
    }
    return {span-k,values};
  }
public:
  explicit Potential(const std::string& path):source_(path) {
    std::ifstream in(path);std::string tag;in>>tag>>degree_;
    require(tag=="EMBER_GIBBS_GAS_V1" && degree_>=3 && degree_<=5,"invalid potential format");
    auto read=[&](std::vector<double>& a) {
      std::size_t n{};in>>n;require(in.good() && n>=2 && n<=1000000,"invalid array size");
      a.resize(n);for(auto& v:a){in>>v;require(in.good() && std::isfinite(v),"invalid table value");}
    };
    read(t_);read(p_);read(coeff_);read(source_t_);read(source_p_);
    for(const auto* axis:{&t_,&p_}) {
      require(axis->size()>=2*static_cast<std::size_t>(degree_+1),"short knot axis");
      const auto n=axis->size()-degree_-1;
      require((*axis)[degree_]<(*axis)[n] && std::is_sorted(axis->begin(),axis->end()),"unordered knot axis");
      for(int k=0;k<=degree_;++k)
        require((*axis)[k]==(*axis)[degree_] && (*axis)[n+k]==(*axis)[n],"unclamped knot axis");
      for(std::size_t k=degree_+1;k<=n;++k)
        require((*axis)[k]>(*axis)[k-1],"repeated interior knot");
    }
    nt_=t_.size()-degree_-1;np_=p_.size()-degree_-1;
    require(coeff_.size()==nt_*np_,"coefficient count does not match axes");
    for(const auto* axis:{&source_t_,&source_p_})
      for(std::size_t i=1;i<axis->size();++i)require((*axis)[i]>(*axis)[i-1],"unordered source axis");
    require(source_t_.size()<=10000000/source_p_.size(),"support mask too large");
    support_.resize(source_t_.size()*source_p_.size());
    for(auto& v:support_){in>>v;require(in.good() && (v==0 || v==1),"invalid source mask");}
    for(std::size_t i=0;i<source_t_.size();++i)for(std::size_t j=0;j<source_p_.size();++j)
      if(support_[i*source_p_.size()+j])
        require(source_t_[i]>=t_[degree_] && source_t_[i]<=t_[nt_]
             && source_p_[j]>=p_[degree_] && source_p_[j]<=p_[np_],"supported source node exceeds potential");
    std::string extra;require(!(in>>extra),"unexpected trailing data");
  }
  double minimum_temperature() const { return std::max(source_t_.front(),t_[degree_]); }
  bool supported(double t,double p) const {
    if(!std::isfinite(t+p) || t<source_t_.front() || t>source_t_.back()
       || p<source_p_.front() || p>source_p_.back())return false;
    auto cell=[](const std::vector<double>& a,double x) {
      return std::min(static_cast<std::size_t>(std::upper_bound(a.begin(),a.end(),x)-a.begin()-1),a.size()-2);
    };
    const auto i=cell(source_t_,t),j=cell(source_p_,p);
    for(int a=0;a<2;++a)for(int b=0;b<2;++b)
      if(!support_[(i+a)*source_p_.size()+j+b])return false;
    return true;
  }
  J value(const J& t,const J& p) const {
    // v2 (solar-grid-v2-dec07): above the source's top temperature (2e6 K for warm helium, 7e6 K for
    // hydrogen) continue G/(RT) at fixed P as its second-order Taylor series in ln T from the top row.
    // For a fully ionized ideal gas G/(RT) is linear in ln T, so this is exact there. Envelope bases of
    // contracting 0.15-0.30 Msun stars pass 2e6 K (0.15 Msun at Teff 7920 K, Dec 9). Limit 5e7 K.
    if(t.value>source_t_.back() && t.value<=std::log(5e7) && supported(source_t_.back(),p.value)) {
      const double tm=source_t_.back();
      const J g=value(J::variable(tm,0),J::variable(p.value,1));
      const J dt=t+J(-tm),dp=p+J(-p.value);
      return J(g.value)+g.d[0]*dt+g.d[1]*dp+(.5*g.h[0][0])*dt*dt+g.h[0][1]*dt*dp+(.5*g.h[1][1])*dp*dp;
    }
    // v2: below the source's low-pressure support at this temperature (hot, low-gravity photospheres:
    // 0.22 Msun at Teff 6770 K, log g 3.4 asks for 1.1e4 K, 2.9e4 dyn/cm2) continue G/(RT) at fixed T as
    // its second-order Taylor series in ln P from the lowest supported pressure, at most 3 e-folds below.
    // Approximate where ionization changes with pressure; exact for a gas of fixed ionization.
    if(!supported(t.value,p.value) && t.value>=source_t_.front() && t.value<=source_t_.back()) {
      for(double pe:source_p_) {
        if(pe<=p.value)continue;
        if(pe>p.value+3)break;
        if(!supported(t.value,pe))continue;
        const J g=value(J::variable(t.value,0),J::variable(pe,1));
        const J dt=t+J(-t.value),dp=p+J(-pe);
        return J(g.value)+g.d[0]*dt+g.d[1]*dp+(.5*g.h[0][0])*dt*dt+g.h[0][1]*dt*dp+(.5*g.h[1][1])*dp*dp;
      }
    }
    if(!supported(t.value,p.value)) {
      std::ostringstream message;message<<std::setprecision(4)
        <<"Gibbs envelope: state outside supported source; T="<<std::exp(t.value)
        <<" K, gas P="<<std::exp(p.value)<<" dyn/cm2, source="<<source_;
      throw std::domain_error(message.str());
    }
    const auto [it,bt]=basis(t_,degree_,t);const auto [ip,bp]=basis(p_,degree_,p);J f;
    for(int a=0;a<=degree_;++a)for(int b=0;b<=degree_;++b)
      f=f+coeff_[(it+a)*np_+ip+b]*bt[a]*bp[b];
    return f;
  }
  void check_join(const Potential& cold) const {
    const double t=minimum_temperature();std::size_t checked=0;
    for(std::size_t i=1;i<source_p_.size();++i) {
      const double p=.5*(source_p_[i-1]+source_p_[i]);
      if(!supported(t,p) || !cold.supported(t,p))continue;
      const J a=value(J::variable(t,0),J::variable(p,1));
      const J b=cold.value(J::variable(t,0),J::variable(p,1));
      auto same=[](double x,double y){return std::abs(x-y)<=1e-7*(1+std::max(std::abs(x),std::abs(y)));};
      require(same(a.value,b.value),"discontinuous potential join");
      for(int j=0;j<2;++j) {
        require(same(a.d[j],b.d[j]),"discontinuous first derivative at join");
        for(int k=0;k<2;++k)require(same(a.h[j][k],b.h[j][k]),"discontinuous response at join");
      }
      ++checked;
    }
    require(checked>0,"potential join has no common supported states");
  }
};

// Optional quantum continuation for a pressure-ionized hydrogen envelope.
// The CMS source uses CP98 above rho=10 g/cm3 and stops at f_WK=0.7.
// Here the same classical liquid plus BC22 quantum term replaces that
// source at high pressure. Matching adds A(P)+T B(P) to Gibbs energy,
// preserving the source's energy/entropy convention at 30000 K.
// The pressure and temperature transitions act on the potential, not on
// independently interpolated thermodynamic quantities.
// Cold continuation of the H source beyond its cold pressure edge: at fixed P, constant cp and enthalpy
// offset in ln T, matched through second derivatives to the source on a smooth reference curve
// T_e(P) lying inside source support. C2 at the reference. P derivatives use central differences.
  constexpr double c0=5.0060397286775045,c1=-0.034709978112004609,c2=0.0044666097119429506;
  // Smooth maximum with the table floor (714 K, 2% above the 700 K source row).
constexpr double soft=.05;
const double floor_t=std::log(714.);
  inline double te(double w){const double u=(c0+c1*w+c2*w*w-floor_t)/soft;return floor_t+soft*std::log1p(std::exp(u));}
  inline double te_d(double w){const double u=(c0+c1*w+c2*w*w-floor_t)/soft,e=1/(1+std::exp(-u));return e*(c1+2*c2*w);}
  inline double te_dd(double w){const double u=(c0+c1*w+c2*w*w-floor_t)/soft,e=1/(1+std::exp(-u)),g=c1+2*c2*w;return e*2*c2+e*(1-e)*g*g/soft;}
J continued_source(const Potential& source,const J& t,const J& p,bool force=false) {
  if(!(force || (ion_mixture_phase_cold_interface && p.value>std::log(2e9) && t.value<te(p.value))))return source.value(t,p);
  // Below T_e(P) hold the thermal expansion: V(P,T)=V_e(P)(T/T_e)^delta_e, so dg/dlnP|T=g_p(T_e)(T_e/T)^(1-delta_e),
  // with constant cp in ln T (g=A e^-x+B+Cx, A=g_xx, C=g_x+g_xx, B=g-g_xx at the reference).
  // First derivatives are continuous with the source.
  struct Row{double h,k,m,gp,del;};
  const auto row=[&](double w) {
    const J g=source.value(J::variable(te(w),0),J::variable(w,1));
    return Row{g.value,g.d[0],g.h[0][0],g.d[1],1+g.h[0][1]/g.d[1]};
  };
  constexpr double eps=.1;  // several source knots
  const double w=p.value;
  const Row a=row(w),u=row(w+eps),v=row(w-eps);
  const double x=t.value-te(w),e=std::exp(-x),del=std::clamp(a.del,0.,1.),del_w=(u.del-v.del)/(2*eps);
  const double ev=std::exp(-(1-del)*x);  // V=V_e (T/T_e)^delta_e
  J G(a.m*e+(a.h-a.m)+(a.k+a.m)*x);
  G.d[0]=-a.m*e+a.k+a.m;G.h[0][0]=a.m*e;
  G.d[1]=a.gp*ev;
  G.h[0][1]=G.h[1][0]=-(1-del)*a.gp*ev;
  G.h[1][1]=((u.gp-v.gp)/(2*eps)+a.gp*((1-del)*te_d(w)+del_w*x))*ev;
  // Keep a positive compressibility far down the continuation: chi=1/(1-g_pp/g_p) at most 10.
  G.h[1][1]=std::min(G.h[1][1],.9*G.d[1]);
  J r(G.value);
  for(int i=0;i<2;++i){r.d[i]=G.d[0]*t.d[i]+G.d[1]*p.d[i];
    for(int j=0;j<2;++j)r.h[i][j]=G.h[0][0]*t.d[i]*t.d[j]
      +G.h[0][1]*(t.d[i]*p.d[j]+p.d[i]*t.d[j])+G.h[1][1]*p.d[i]*p.d[j]
      +G.d[0]*t.h[i][j]+G.d[1]*p.h[i][j];}
  return r;
}
J quantum_hydrogen(const Potential& source,const J& t,const J& p) {
  // Optional lower pressure band for colder envelopes: lower limits scale with the band.
  const double band_low=envelope_quantum_band_low,band_high=band_low*(band_low<6e13?10.:1.1e14/6e13);
  const bool lowered=band_low<6e13;
  constexpr double R=constants::R_gas*1.00782503;
  const double T=std::exp(t.value),P=std::exp(p.value);
  if(P<=band_low || T>=(lowered?12000:30000))return continued_source(source,t,p);
  if(T<(lowered?.5:4000))throw std::domain_error("quantum envelope: assessed join requires T >= 4000 K");
  const auto dense=[lowered](double T,double P) {
    ColdHeliumOptions o;o.minimum_density=lowered?.1:3.;if(lowered)o.maximum_electron_temperature_ratio=.2;o.cold_envelope_softmin=lowered;o.max_mixture_hydrogen=1.;o.max_mixture_metals=0.;
    o.bc22_proton_extension=true;o.proton_exchange_extension=true;o.liquid_continuation_gamma=200.;
    // No helium is present. Its otherwise unconditional liquid-domain test
    // is immaterial; the occupied hydrogen retains its own Gamma/theta limits.
    o.max_helium_gamma=600.;
    Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;c.X={};c.X[0]=1.;
    double rho=12*std::pow(P/4.15e14,.55);
    HelmholtzJet f{};
    for(int n=0;n<(lowered?40:15);++n) {
      if(!(rho>=(lowered?.1:3.) && rho<=(lowered?2000:200))){std::ostringstream m;m<<std::setprecision(5)<<"quantum envelope: density outside window T="<<T<<" P="<<P<<" rho="<<rho<<" n="<<n;throw std::domain_error(m.str());}
      f=cold_helium_material_jets(T,rho,c,1,o)[0];
      const double pressure=rho*T*f[0][1],chi=pressure>0?1+f[0][2]/f[0][1]:0.;
      const double error=pressure>0?std::log(pressure/P):0.;
      if(std::abs(error)<1e-11&&chi>.2)break;
      if(n==(lowered?39:14))throw std::domain_error("quantum envelope: density inversion failed");
      // Near the metallic-H cold zero-pressure density chi is small: bound the step and stay on its stiff side.
      if(lowered) rho*=(chi<.2||!std::isfinite(error))?1.2:std::exp(std::clamp(-error/chi,-.3,.3));
      else rho*=std::exp(-error/chi);
    }
    const double gp=P/(rho*T),chi=1+f[0][2]/f[0][1],chiT=1+f[1][1]/f[0][1];
    const double delta=chiT/chi,cv=-f[1][0]-f[2][0],cp=cv+gp*chiT*delta;
    if(!(cv>0 && cp>0 && chi>0))throw std::domain_error("quantum envelope: nonpositive response");
    J g((f[0][0]+gp)/R);
    g.d={ (f[1][0]-gp)/R,gp/R };
    g.h[0][0]=-cp/R-g.d[0];g.h[0][1]=g.h[1][0]=(delta-1)*gp/R;
    g.h[1][1]=(1-1/chi)*gp/R;
    return g;
  };
  const double ta=std::log(lowered?12000.:30000.);const double match_T=std::exp(ta);
  // Match on the reference curve when lowered: both branches then extrapolate downward in T from one
  // nearby state and their difference, which the pressure band multiplies by dw/dlnP, stays small.
  const auto difference=[&](double w) {
    if(lowered)return J(source.value(J::variable(te(w),0),J::variable(w,1))-dense(std::exp(te(w)),std::exp(w)));
    return source.value(J::variable(ta,0),J::variable(w,1))-dense(match_T,std::exp(w));
  };
  J a,b;
  if(lowered) {
    // The match A(P),B(P) depends only on P: cubic Lagrange on a fixed 0.02 ln P grid, each node solved
    // once per thread and table. Keeps the same functions at far lower cost (error ~h^4).
    struct Key{const Potential* s;long i;bool operator==(const Key&)const=default;};
    struct Hash{std::size_t operator()(const Key& k)const{return std::hash<const void*>()(k.s)^std::hash<long>()(k.i*2654435761L);}};
    static thread_local std::unordered_map<Key,std::array<double,2>,Hash> memo;
    constexpr double gh=.02;
    const long base=static_cast<long>(std::floor(p.value/gh));
    const double u=p.value/gh-base;
    const auto node=[&](long i)->std::array<double,2> {
      auto it=memo.find({&source,i});if(it!=memo.end())return it->second;
      const J d=difference(i*gh);
      return memo[{&source,i}]=std::array<double,2>{d.value,d.value+d.d[0]};
    };
    const std::array<std::array<double,2>,4> n{node(base-1),node(base),node(base+1),node(base+2)};
    // Lagrange weights at nodes -1,0,1,2 and their u derivatives
    const double w0=-u*(u-1)*(u-2)/6,w1=(u+1)*(u-1)*(u-2)/2,w2=-(u+1)*u*(u-2)/2,w3=(u+1)*u*(u-1)/6;
    const double d0=-(3*u*u-6*u+2)/6,d1=(3*u*u-4*u-1)/2,d2=-(3*u*u-2*u-2)/2,d3=(3*u*u-1)/6;
    const double e0=-(6*u-6)/6,e1=(6*u-4)/2,e2=-(6*u-2)/2,e3=6*u/6;
    const auto make=[&](int c) {
      J r(w0*n[0][c]+w1*n[1][c]+w2*n[2][c]+w3*n[3][c]);
      r.d[1]=(d0*n[0][c]+d1*n[1][c]+d2*n[2][c]+d3*n[3][c])/gh;
      r.h[1][1]=(e0*n[0][c]+e1*n[1][c]+e2*n[2][c]+e3*n[3][c])/(gh*gh);
      return r;
    };
    a=make(0);b=make(1);
  } else {
    const J d=difference(p.value);
    constexpr double h=1e-3;
    const J plus=difference(p.value+h),minus=difference(p.value-h);
    a=J(d.value);b=J(d.value+d.d[0]);
    a.d[1]=d.d[1];a.h[1][1]=d.h[1][1];
    b.d[1]=d.d[1]+d.h[0][1];
    b.h[1][1]=d.h[1][1]+(plus.h[0][1]-minus.h[0][1])/(2*h);
  }
  // Compose the local pressure jets with gas pressure (which may itself
  // depend on temperature when total pressure includes radiation).
  const auto compose=[&](const J& v) {
    J r(v.value);
    for(int i=0;i<2;++i){r.d[i]=v.d[0]*t.d[i]+v.d[1]*p.d[i];
      for(int j=0;j<2;++j)r.h[i][j]=v.h[0][0]*t.d[i]*t.d[j]
        +v.h[0][1]*(t.d[i]*p.d[j]+p.d[i]*t.d[j])+v.h[1][1]*p.d[i]*p.d[j]
        +v.d[0]*t.h[i][j]+v.d[1]*p.h[i][j];}
    return r;
  };
  J ta_local(lowered?te(p.value):ta);
  if(lowered){ta_local.d[1]=te_d(p.value);ta_local.h[1][1]=te_dd(p.value);}
  const J ratio=exp(compose(ta_local)-t);
  const J q=compose(dense(T,P))+compose(a)*ratio+compose(b)*(1-ratio);
  const auto rising=[](const J& x,double lo,double hi) {
    if(x.value<=lo)return J(0.);if(x.value>=hi)return J(1.);
    const J u=(x-lo)/(hi-lo);return u*u*u*(10+u*(-15+6*u));
  };
  const J w=rising(p,std::log(band_low),std::log(band_high))*(1-rising(t,std::log(lowered?8000.:18000.),ta));
  if(w.value==1)return q;
  return (1-w)*continued_source(source,t,p)+w*q;
}

// Optional low-temperature continuation of a cold source below its last supported row Tj. The table's excess
// over the ideal monatomic gas at Tj is split as K(P) e^{-x} + L(P) + x M(P), x = ln(T/Tj): K carries
// the constant energy offset and the second-virial term (both proportional to 1/T at fixed P); L and M
// are the small remainder. The three are fixed by the excess and its first two ln T derivatives at Tj,
// so the join is C2. P derivatives of K and M use central differences of the table jets in ln P.
// Admitted for 300 K <= T < Tj and P <= 3e9 dyn/cm2 only.
J low_temperature_extension(const Potential& he,const J& t,const J& pg,double tj,double A,bool extended_pressure) {
  using namespace constants;
  if(!((t.value>=std::log(ion_mixture_phase_cold_interface?.5:300.) && pg.value<=std::log(3e9))
      || (extended_pressure && t.value>=std::log(600.) && pg.value<=std::log(6e9))))
    throw std::domain_error("Gibbs envelope: outside low-temperature extension");
  const double mass=A*amu,c0=3*std::log(h)-1.5*std::log(2*M_PI*mass*kB)-std::log(kB);
  auto excess=[&](double w) {
    J ideal((w-2.5*tj+c0)/A);ideal.d={-2.5/A,1/A};
    return he.value(J::variable(tj,0),J::variable(w,1))-ideal;
  };
  const double w=pg.value,x=t.value-tj,step=1e-3;
  const J D=excess(w),Dp=excess(w+step),Dm=excess(w-step);
  const double K=D.h[0][0],Kw=(Dp.h[0][0]-Dm.h[0][0])/(2*step),Kww=(Dp.h[0][0]-2*D.h[0][0]+Dm.h[0][0])/(step*step);
  const double Dtww=(Dp.h[0][1]-Dm.h[0][1])/(2*step);
  const double L=D.value-K,Lw=D.d[1]-Kw,Lww=D.h[1][1]-Kww;
  const double M=D.d[0]+K,Mw=D.h[0][1]+Kw,Mww=Dtww+Kww;
  const double ex=std::exp(-x);
  const double e=(w-2.5*t.value+c0)/A+K*ex+L+x*M;
  const double eu=-2.5/A-K*ex+M,euu=K*ex;
  const double ew=1/A+Kw*ex+Lw+x*Mw,euw=-Kw*ex+Mw,eww=Kww*ex+Lww+x*Mww;
  J out(e);
  for(int i=0;i<2;++i) {
    out.d[i]=eu*t.d[i]+ew*pg.d[i];
    for(int j=0;j<2;++j)out.h[i][j]=euu*t.d[i]*t.d[j]+euw*(t.d[i]*pg.d[j]+t.d[j]*pg.d[i])+eww*pg.d[i]*pg.d[j]
        +eu*t.h[i][j]+ew*pg.h[i][j];
  }
  return out;
}

struct MetalGas {
  double ions{},electrons{},ion_reference{},number_entropy{},electron_reference{};
  MetalGas() {
    using namespace constants;
    const auto reference=[](double mass,double spin) {
      return 1.5*std::log(h*h/(2*M_PI*mass*kB))-std::log(spin*kB);
    };
    for(const auto& e:gs98_metals) {
      const double n=e.fraction/e.mass_number;
      ions+=n;electrons+=n*e.charge;
      ion_reference+=n*reference(e.atomic_weight/NA,1.);
      number_entropy+=n*std::log(n);
    }
    electron_reference=reference(me,2.);
  }
};
} // namespace

struct GibbsEnvelope::Impl {
  Potential h,he,hw,hew;
  EnvelopeMetals metals;
  bool cold_hydrogen_extension;
  double hydrogen_low_join{},helium_low_join{};
  explicit Impl(const Files& f,EnvelopeMetals m):h(f.hydrogen),he(f.helium),hw(f.hydrogen_warm),hew(f.helium_warm),metals(m),cold_hydrogen_extension(f.cold_hydrogen_extension),hydrogen_low_join(f.hydrogen_low_join),helium_low_join(f.helium_low_join) {
    for(double join:{f.hydrogen_low_join,f.helium_low_join})
      require(join==0 || (std::isfinite(join) && join>=300 && join<=2000),"low-temperature join must be 0 or 300-2000 K");
    hw.check_join(h);hew.check_join(he);
  }
};
GibbsEnvelope::GibbsEnvelope(const Files& f,EnvelopeMetals m):impl_(std::make_unique<Impl>(f,m)) {}
GibbsEnvelope::~GibbsEnvelope()=default;

GibbsEnvelope::Thermodynamics GibbsEnvelope::evaluate(double T,double P,const Composition& c) const {
  return evaluate_impl(T,P,c,true);
}
GibbsEnvelope::Thermodynamics GibbsEnvelope::evaluate_gas(double T,double P,const Composition& c) const {
  return evaluate_impl(T,P,c,false);
}
GibbsEnvelope::Thermodynamics GibbsEnvelope::evaluate_impl(double T,double P,const Composition& c,bool radiation) const {
  require(std::isfinite(T+P) && T>0 && P>0,"invalid temperature or pressure");
  require(c.basis==AbundanceBasis::baryon_mass,"baryon mass fractions required");
  require(std::isfinite(c.sum()) && std::abs(c.sum()-1)<1e-12,"composition is not normalized");
  for(double x:c.X)require(std::isfinite(x) && x>=0,"invalid mass fraction");
  const double X=c.h1(),D=c[Species::H2],Y3=c[Species::He3],Y4=c[Species::He4],Z=c.Z();
  require(D<=1e-4 && Z<=.04,"composition outside trace-D and metal approximation");
  require(impl_->metals!=EnvelopeMetals::reject || Z<=1e-12,"metal approximation must be selected explicitly");
  require(impl_->metals==EnvelopeMetals::reject || Z==0 || c.metal_inventory==MetalInventory::gs98,"GS98 metal distribution required");
  const J t=J::variable(std::log(T),0),p=J::variable(std::log(P),1);
  const J Pg=radiation?exp(p)-constants::a_rad/3.*exp(4.*t):exp(p);
  require(Pg.value>0,"nonpositive gas pressure");
  const J pg=log(Pg);
  J f;
  if(X+D>0) {
    const auto& h=(t.value>impl_->hw.minimum_temperature()||(ion_mixture_phase_cold_interface&&pg.value>std::log(2e9)))?impl_->hw:impl_->h;
    // Continue the source's molecular heat capacity; its low-T rotational change is an assessed approximation.
    const double hjoin=impl_->hydrogen_low_join;
    if(hjoin>0 && t.value<std::log(hjoin))
    {
      // Above 2e9 dyn/cm2 fade to the cold continuation, which needs no 3e9 pressure limit.
      const double lo=std::log(2e9),hi=std::log(3e9);
      // Below 160 K the low-T excess form loses compressibility: use the held-expansion continuation.
      if(ion_mixture_phase_cold_interface && t.value<=std::log(120.)) {
        f=(X+D/2.)*(constants::R_gas*1.00782503)*continued_source(impl_->hw,t,pg,true);
      } else if(ion_mixture_phase_cold_interface && pg.value<=lo && t.value<std::log(160.)) {
        const J c=continued_source(impl_->hw,t,pg,true);
        const double tlo=std::log(120.),thi=std::log(160.);
        if(t.value<=tlo)f=(X+D/2.)*(constants::R_gas*1.00782503)*c;
        else {
          const J u=(t-tlo)/(thi-tlo);const J weight=1-u*u*u*(10+u*(-15+6*u));
          f=(X+D/2.)*(constants::R_gas*1.00782503)*((1-weight)*low_temperature_extension(impl_->h,t,pg,std::log(hjoin),1.00782503,impl_->cold_hydrogen_extension)+weight*c);
        }
      } else if(ion_mixture_phase_cold_interface && pg.value>lo) {
        const J c=continued_source(impl_->hw,t,pg);
        if(pg.value>=hi)f=(X+D/2.)*(constants::R_gas*1.00782503)*c;
        else {
          const J u=(pg-lo)/(hi-lo);const J weight=u*u*u*(10+u*(-15+6*u));
          f=(X+D/2.)*(constants::R_gas*1.00782503)*((1-weight)*low_temperature_extension(ion_mixture_phase_cold_interface&&pg.value>std::log(2e9)?impl_->hw:impl_->h,t,pg,std::log(hjoin),1.00782503,impl_->cold_hydrogen_extension)+weight*c);
        }
      } else
      f=(X+D/2.)*(constants::R_gas*1.00782503)*low_temperature_extension(ion_mixture_phase_cold_interface&&pg.value>std::log(2e9)?impl_->hw:impl_->h,t,pg,std::log(hjoin),1.00782503,impl_->cold_hydrogen_extension);
    }
    else {
      if(impl_->cold_hydrogen_extension && Pg.value>envelope_quantum_band_low && T<(envelope_quantum_band_low<6e13?12000.:30000.))
        require(X>=.999,"quantum hydrogen continuation requires X>=0.999");
      f=(X+D/2.)*(constants::R_gas*1.00782503)*(impl_->cold_hydrogen_extension?
          quantum_hydrogen(h,t,pg):h.value(t,pg));
    }
  }
  const double heweight=Y4+4./3.*Y3;
  if(heweight>0) {
    const auto& he=t.value>impl_->hew.minimum_temperature()?impl_->hew:impl_->he;
    const double hejoin=impl_->helium_low_join;
    if(ion_mixture_phase_cold_interface && heweight<1e-6 && T<5000 && X+D>0) {
      // Trace He in the cold H envelope, beyond the helium tables: carried on the H potential (weight <1e-6).
      f=f+heweight*(constants::R_gas*4.00260325/4.)*(f/((X+D/2.)*(constants::R_gas*1.00782503)));
    }
    else if(hejoin>0 && t.value<std::log(hejoin))
      f=f+heweight*(constants::R_gas*4.00260325/4.)*low_temperature_extension(impl_->he,t,pg,std::log(hejoin),4.00260325,impl_->cold_hydrogen_extension);
    else f=f+heweight*(constants::R_gas*4.00260325/4.)*he.value(t,pg);
  }
  // The isotope terms alter the classical entropy reference but not heat
  // capacity. Trace D omits molecular rotational and zero-point isotope shifts.
  f=f+constants::R_gas*(.5*Y3*std::log(4.00260325/3.01602932)
                        +.75*D*std::log(1.00782503/2.01410177812));
  const double n[]={X,D/2.,Y3/3.,Y4/4.};double total=0,number_entropy=0;
  for(double v:n)if(v>0){total+=v;number_entropy+=v*std::log(v);}
  if(impl_->metals!=EnvelopeMetals::reject && Z>0) {
    static const MetalGas metal;
    f=f+constants::R_gas*Z*(metal.ions*(pg-2.5*t)+metal.ion_reference);
    total+=Z*metal.ions;
    number_entropy+=Z*(metal.ions*std::log(Z)+metal.number_entropy);
    if(impl_->metals==EnvelopeMetals::ionized) {
      const double electrons=Z*metal.electrons;
      f=f+constants::R_gas*electrons*(pg-2.5*t+metal.electron_reference);
      total+=electrons;number_entropy+=electrons*std::log(electrons);
    }
  }
  f=f-constants::R_gas*(total*std::log(total)-number_entropy);
  const double gp=f.d[1],cp=-(f.d[0]+f.h[0][0]),delta=1+f.h[0][1]/gp;
  const double chi=1/(1-f.h[1][1]/gp);
  // Cold closure: in the narrow pressure blend between continuations chi is ill-determined and cv
  // (only a diagnostic here; the integration uses rho and grad) is held positive.
  const double cv=(ion_mixture_phase_cold_interface&&T<35000)?std::max(cp-gp*delta*delta*chi,.01*cp):cp-gp*delta*delta*chi;
  const double rho=P/(T*gp),grad=gp*delta/cp;
  if(rho>1e5 && T<5000) {std::ostringstream m;m<<std::setprecision(5)<<"cold envelope density runaway T="<<T<<" Pg="<<Pg.value<<" rho="<<rho<<" gp="<<gp<<" X="<<X;require(false,m.str().c_str());}
  if(!(std::isfinite(rho+cp+delta+chi+cv) && rho>0 && cp>0 && chi>0 && cv>0)) {
    std::ostringstream message;message<<std::setprecision(5)<<"nonphysical mixture response T="<<T<<" Pg="<<Pg.value<<" rho="<<rho<<" cp="<<cp<<" cv="<<cv<<" delta="<<delta<<" chi="<<chi;
    require(false,message.str().c_str());
  }
  const double entropy=-(f.value+f.d[0]),energy=-T*(f.d[0]+gp);
  require(std::isfinite(entropy+energy),"nonfinite entropy or energy");
  return {{rho,cp,delta,grad,chi},entropy,energy};
}
EnvelopeThermodynamics::State GibbsEnvelope::at_pressure(double t,double p,const Composition& c,double& guess) const {
  const auto result=evaluate(std::exp(t),std::exp(p),c).pressure;guess=std::log(result.rho);return result;
}
double GibbsEnvelope::rho_from_PT(double T,double P,const Composition& c,double) const {
  return evaluate(T,P,c).pressure.rho;
}
} // namespace ember

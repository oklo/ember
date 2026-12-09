// Coulomb-suppressed proton exchange admission and its explicit-exchange sensitivity arm at the
// refused 334.9 K stellar state (T=3.147e4, rho=1158, X=.9026) and at nearby/colder envelope states.
#include "ember/cold_helium_base.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/hhe_phase.hpp"
#include <string>
#include "ember/detail/ion_ocp_components.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <tuple>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
Composition comp(double X,double Y3,double Z){auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;
  c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;return c;}
// Options of the dense H/He transition as selected by the production configuration.
ColdHeliumOptions production() {
  ColdHeliumOptions o;o.mixture_phase=true;o.liquid_continuation_gamma=200;o.nonlinear_hhe_mixing=true;
  o.reduced_hydrogen_anharmonic=true;o.deep_solid=true;o.trace_quantum_extension=true;o.crystal_quantum_extension=true;
  o.warm_liquid_mixture_coupling=true;o.bc22_proton_extension=true;o.ultratrace_hydrogen=1e-4;o.phase_liquid_gamma=400;
  o.max_mixture_hydrogen=1.;o.minimum_density=300.;
  return o;
}
bool admitted(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  try{cold_helium_validate(T,rho,c,o);return true;}
  catch(const std::domain_error& e){if(std::getenv("VERBOSE"))std::cerr<<e.what()<<'\n';return false;}
}
double xi(double T,double rho,double X) {
  constexpr double pi=std::numbers::pi;const double hbar=constants::h/(2*pi);
  return .5*rho*X/constants::amu*std::pow(2*pi*hbar*hbar/(constants::amu*constants::kB*T),1.5);
}
}
int main(){
  // Independent fugacity expansion for an ideal spin-1/2 Fermi gas:
  // xi=sum (-1)^(j+1) z^j/j^(3/2), P/(n kT)=f_(5/2)(z)/xi.
  // F/(N kT)=ln z-P/(n kT). This fixes the virial convention independently
  // of the EOS formula and catches a factor of two from the spin degeneracy.
  {
    constexpr double fugacity=1e-4;
    double number=0,pressure=0;
    for(int j=1;j<=5;++j) {
      const double term=(j%2?1.:-1.)*std::pow(fugacity,j);
      number+=term/std::pow(j,1.5);pressure+=term/std::pow(j,2.5);
    }
    const double coefficient=(std::log(fugacity)-pressure/number-std::log(number)+1)/number;
    check(std::abs(coefficient*std::pow(2.,2.5)-1)<1e-5,"Fermi virial from fugacity",coefficient);
  }
  // The optional correlated-liquid approximation keeps finite domain bounds.
  check(!proton_liquid_domain(250,75,.31,true,false),"default exchange bound .3",0);
  check(proton_liquid_domain(250,75,.69,true,true),"suppressed exchange admitted",0);
  check(proton_liquid_domain(250,139,.89,true,true),"colder correlated liquid admitted",0);
  check(!proton_liquid_domain(250,75,.91,true,true),"exchange .9 ceiling",0);
  check(!proton_liquid_domain(250,29,.4,true,true),"weak coupling keeps .3",0);
  check(proton_liquid_domain(250,29,.29,true,true),"weak coupling, small exchange",0);
  check(!proton_liquid_domain(199,75,.4,true,true),"rs >= 200 retained",0);
  check(proton_liquid_domain(250,160,.4,true,true),"conditional Gamma160 continuation",0);
  check(!proton_liquid_domain(250,160.01,.4,true,true),"Gamma_H <= 160 retained",0);
  check(trace_hydrogen_quantum_bound(12,2e-7,1e-30,true,true)==28 && trace_hydrogen_quantum_bound(12,2e-7,1e-30,true)==16
        && trace_hydrogen_quantum_bound(12,1e-4,1e-30,true,true)==12,"cold trace-H ceiling",0);
  // The 360.6 K continuation seeks this dilute liquid while testing a
  // helium crystal. The previous trace ramp excludes it before stationarity.
  {
    auto old=production();old.mixture_phase=false;old.deep_solid=false;
    old.phase_model_branch=true;old.max_helium_gamma=400;old.cold_trace_hydrogen=true;
    auto band=old;band.dilute_hydrogen_band=true;
    for(double X:{9.8e-5,1.0001e-4,3e-4,6e-4}) {
      const auto c=comp(X,7e-8,6e-8);
      check(!admitted(37160.,9887.,c,old),"old comparison range reproduced",X);
      check(admitted(37160.,9887.,c,band),"dilute comparison range admitted",X);
      HHePhaseOptions p;p.ultratrace_hydrogen=1e-4;p.maximum_liquid_gamma=400;
      p.bc22_proton_extension=true;p.cold_trace_hydrogen=true;p.trace_quantum_extension=true;
      p.crystal_quantum_extension=true;p.dilute_hydrogen_band=true;
      const PhaseCoordinates q{std::log(37160.),std::log(9887.),X,c.X[1],c.Z()};
      for(auto which:{HHePhase::liquid,HHePhase::solid}) {
        const auto v=hhe_phase_potential(q,which,p);
        check(-v.gradient[0]-v.hessian[0][0]>0&&v.gradient[1]+v.hessian[1][1]>0,
              "dilute phase thermal and pressure stability",X);
        constexpr double d=1e-4;auto lo=q,hi=q;lo[2]*=std::exp(-d);hi[2]*=std::exp(d);
        const auto l=hhe_phase_potential(lo,which,p),r=hhe_phase_potential(hi,which,p);
        const double fd=(r.gradient[2]-l.gradient[2])/(hi[2]-lo[2]);
        check(std::abs(fd/v.hessian[2][2]-1)<1e-5,"dilute composition derivative",X);
      }
    }
    check(!admitted(37160.,9887.,comp(.001,7e-8,6e-8),band),"band upper edge retained",0);
    check(!admitted(37160.,9887.,comp(3e-4,7e-8,2e-6),band),"comparison metal edge retained",0);
    band.cold_trace_hydrogen=false;
    check(!admitted(37160.,9887.,comp(3e-4,7e-8,6e-8),band),"band dependency enforced",0);
  }
  // Captured 399 K failure: a trace-metal crystal candidate crosses Z=1e-8,
  // while H remains ultratrace. Both comparison phases share the admitted
  // trace-metal range; the ordinary material keeps its old limit.
  {
    const auto c=comp(1.79544e-8,6.7664e-8,6.20474e-8);
    auto liquid=production();liquid.mixture_phase=false;liquid.deep_solid=false;
    liquid.phase_model_branch=true;liquid.max_helium_gamma=400;
    auto ordinary=liquid;ordinary.phase_model_branch=false;ordinary.mixture_phase=true;
    check(!admitted(45960.,9964.,c,ordinary),"ordinary metal range retained",0);
    auto off=liquid;off.trace_quantum_extension=false;
    check(!admitted(45960.,9964.,c,off),"comparison extension still opt-in",0);
    HHePhaseOptions phase;phase.ultratrace_hydrogen=1e-4;phase.maximum_liquid_gamma=400;
    phase.bc22_proton_extension=true;phase.trace_quantum_extension=true;phase.crystal_quantum_extension=true;
    for(double T:{45000.,45960.,46500.,47500.}) {
      check(admitted(T,9964.,c,liquid),"enriched trace comparison admitted",T);
      const PhaseCoordinates q{std::log(T),std::log(9964.),c.X[0],c.X[1],c.Z()};
      for(auto branch:{HHePhase::liquid,HHePhase::solid}) {
        const auto a=hhe_phase_potential(q,branch,phase);
        check(-a.gradient[0]-a.hessian[0][0]>0 && a.gradient[1]+a.hessian[1][1]>0,
              "captured comparison stability",T);
        constexpr double h=1e-4;auto lo=q,hi=q;lo[0]-=h;hi[0]+=h;
        const auto l=hhe_phase_potential(lo,branch,phase),r=hhe_phase_potential(hi,branch,phase);
        const double fd=(r.gradient[0]-l.gradient[0])/(2*h);
        check(std::abs(fd/a.hessian[0][0]-1)<1e-6,"phase thermal derivative",T);
      }
    }
    check(!admitted(45960.,9964.,comp(c.X[0],c.X[1],2e-6),liquid),"comparison metal ceiling retained",0);
    check(!admitted(45960.,9964.,comp(.002,c.X[1],c.Z()),liquid),"non-trace H unchanged",0);
  }
  // The actual refused state and the occupied H-rich cells scaled to colder surface temperatures (T ~ Teff^2.05).
  const auto base=production();auto ext=base;ext.proton_exchange_extension=true;
  ext.phase_liquid_gamma=600.; // comparison-liquid range used by the current star
  const auto refused=comp(.9026,.09739,5e-14);
  check(!admitted(3.14e4,1158,refused,base),"334.9 K refusal reproduced",xi(3.14e4,1158,.9026));
  check(admitted(3.14e4,1158,refused,ext),"334.9 K refusal admitted",xi(3.14e4,1158,.9026));
  const std::tuple<double,double,double,double> cells[]={{1029.46,31623.3,.9025,.09749},{966.69,31608.2,1-5.5e-8,5.4e-8},
      {889.151,31560.4,1-1e-12,1e-14},{864.577,31543.4,1-1e-12,1e-14}};
  for(double teff:{334.9,317.,297.,280.,262.,250.})
    for(auto [rho,T0,X,Y3]:cells) {
      // The colder mixed cell needs the separate H/He equilibrium provider.
      // Keep that phase restriction: this direct-material test covers pure H.
      if(teff<262. && X<.999)continue;
      const double T=T0*std::pow(teff/334.9,2.05);const auto c=comp(X,Y3,5e-14);
      check(admitted(T,rho,c,ext),"occupied H-rich cell admitted",teff);
      for(double s:{0.,1.}) {
        auto o=ext;o.proton_exchange_scale=s;
        const auto j=cold_helium_material_jets(T,rho,c,10,o);
        const auto r=helmholtz_response(T,rho,j[0]).state;
        check(r.cv>0&&r.chiRho>0&&r.P>0,"thermally and mechanically stable",teff);
        // Heat capacity equals the energy derivative of the same potential (first law, both arms).
        constexpr double h=1e-4;
        auto energy=[&](double t){return helmholtz_response(t,rho,cold_helium_material_jets(t,rho,c,1,o)[0]).state.E;};
        const double cv=(energy(T*std::exp(h))-energy(T*std::exp(-h)))/(2*h*T);
        check(std::abs(cv/r.cv-1)<1e-5,"Cv equals dE/dT",cv/r.cv-1);
        auto pressure=[&](double d){return helmholtz_response(T,d,cold_helium_material_jets(T,d,c,1,o)[0]).state.P;};
        const double chi=(std::log(pressure(rho*std::exp(h)))-std::log(pressure(rho*std::exp(-h))))/(2*h);
        check(std::abs(chi/r.chiRho-1)<1e-5,"chiRho equals dlnP/dlnrho",chi/r.chiRho-1);
      }
      // The explicit arm adds s X R xi_e/2^(5/2) to F/T per mass, with xi_e = n_e lambda^3/2 at the
      // linear-mixing common electron density, and all its derivatives follow from that one term.
      auto on=ext;on.proton_exchange_scale=1;
      const auto a=cold_helium_material_jets(T,rho,c,10,ext),b=cold_helium_material_jets(T,rho,c,10,on);
      const double ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+gs98_ion_moment(1)*c.Z();
      const double expect=c.X[0]*constants::R_gas*xi(T,rho,ye)/std::pow(2.,2.5);
      const double d=b[0][0][0]-a[0][0][0];
      check(std::abs(d/expect-1)<1e-8,"exchange free energy",d/expect-1);
      if(std::getenv("VERBOSE"))std::cerr<<d<<" "<<b[0][1][0]-a[0][1][0]<<" "<<b[0][0][1]-a[0][0][1]<<" "<<b[0][2][0]-a[0][2][0]<<"\n";
      check(std::abs((b[0][1][0]-a[0][1][0])/(-1.5*expect)-1)<1e-8,"exchange dlnT",0);
      check(std::abs((b[0][0][1]-a[0][0][1])/expect-1)<1e-8,"exchange dlnrho",0);
      check(std::abs((b[0][2][0]-a[0][2][0])/(2.25*expect)-1)<1e-8,"exchange d2lnT",0);
      check(std::abs((b[0][3][0]-a[0][3][0])/(-3.375*expect)-1)<1e-8,"exchange d3lnT",0);
      // X derivative (channel 1): d/dX of X*xi_e(ye(X)), with ye at fixed rho rising as He4 is replaced by H.
      const double dx=b[1][0][0]-a[1][0][0],dexp=expect/c.X[0]+expect*(1-.5)/ye;
      check(std::abs(dx/dexp-1)<1e-7,"exchange composition derivative",dx/dexp-1);
    }
  // Beyond the new ceilings the refusal is retained.
  {const auto c=comp(1-1e-12,1e-14,5e-14);
   check(!admitted(31560.4*std::pow(220/334.9,2.05),889.151,c,ext),"colder proton ceiling retained",0);}
  // Ultratrace H in the crystallized He core (cell 358 of the 334.9 K profile scaled to 250 K: theta_H ~ 24.4).
  // With deep_solid off the He crystal itself refuses later; only the proton message is tested there.
  {auto liquid=production();liquid.deep_solid=false;auto cold=liquid;cold.cold_trace_hydrogen=true;
   const auto c=comp(1.97e-7,9.757e-8,1e-30);const double T=1.756e4;
   auto proton_refusal=[&](const ColdHeliumOptions& o){try{cold_helium_validate(T,5988,c,o);return false;}
     catch(const std::domain_error& e){return std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}};
   check(proton_refusal(liquid),"trace-H theta16 default",0);
   check(!proton_refusal(cold),"cold trace-H admitted",0);
   auto o=production();o.cold_trace_hydrogen=true;
   check(admitted(T,5988,c,o),"cold trace-H admitted in the deep-solid configuration",0);
   const auto r=helmholtz_response(T,5988,cold_helium_material_jets(T,5988,c,10,o)[0]).state;
   check(r.cv>0&&r.chiRho>0,"cold trace-H stable",0);
   auto bad=cold;bad.trace_quantum_extension=false;check(!admitted(T,5988,c,bad),"requires trace extension",0);
   // HHe phase validation (equilibrium provider) shares the bound.
   HHePhaseOptions p;p.ultratrace_hydrogen=1e-4;p.trace_quantum_extension=true;p.crystal_quantum_extension=true;
   p.bc22_proton_extension=true;p.maximum_liquid_gamma=400;
   const PhaseCoordinates q{std::log(T),std::log(5988.),c.X[0],c.X[1],1e-30};
   auto phase_ok=[&](const HHePhaseOptions& h){try{hhe_phase_potential(q,HHePhase::solid,h);return true;}
     catch(const std::domain_error& e){if(std::getenv("VERBOSE"))std::cerr<<e.what()<<'\n';return false;}};
   // Comparison liquid to Gamma_He 600: the occupied He crystal keeps full solid weight (liquid stays above).
   {auto w=o;w.phase_liquid_gamma=600;
    for(double t:{T,T*1.1,T*1.25}) {
      const double ne=5988*(c.X[0]+(2./3)*c.X[1]+.5*c.X[2])/constants::amu;
      const double gamma_he=detail::ioffe::plasma(std::log(t),std::log(ne),4.,2.).gami;
      const double solid=cold_helium_solid_response(t,5988,c,w)[0];
      check(solid>.999999,"comparison liquid above the crystal",gamma_he);
      if(std::getenv("VERBOSE"))std::cerr<<"Gamma_He "<<gamma_he<<" solid weight "<<solid<<'\n';}}
   check(!phase_ok(p),"phase default refuses",0);p.cold_trace_hydrogen=true;check(phase_ok(p),"phase cold trace admitted",0);}
  // The extension requires the BC22 proton extension; the scale is bounded.
  {auto bad=ext;bad.bc22_proton_extension=false;check(!admitted(3.147e4,1158,refused,bad),"requires bc22 extension",0);
   bad=ext;bad.proton_exchange_scale=1.5;check(!admitted(3.147e4,1158,refused,bad),"scale bounded",0);}
  std::cout<<"proton exchange: failures "<<failures<<'\n';
  return failures?1:0;
}

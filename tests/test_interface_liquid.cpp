// Interface liquid window (Gamma_mix <= 165/175) and its progressive-freezing latent-heat arm at the occupied
// H/He interface cells 405 (X .199) and 406 (X .517, Y3 .267) of the 334.9 K profile scaled to colder Teff.
#include "ember/cold_helium_base.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <tuple>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
Composition comp(double X,double Y3,double Z){auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;
  c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;return c;}
ColdHeliumOptions production() {
  ColdHeliumOptions o;o.mixture_phase=true;o.liquid_continuation_gamma=200;o.nonlinear_hhe_mixing=true;
  o.reduced_hydrogen_anharmonic=true;o.deep_solid=true;o.trace_quantum_extension=true;o.crystal_quantum_extension=true;
  o.warm_liquid_mixture_coupling=true;o.bc22_proton_extension=true;o.ultratrace_hydrogen=1e-4;o.phase_liquid_gamma=600;
  o.max_mixture_hydrogen=1.;o.minimum_density=300.;o.proton_exchange_extension=true;
  return o;
}
bool admitted(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  try{cold_helium_validate(T,rho,c,o);return true;}
  catch(const std::domain_error& e){if(std::getenv("VERBOSE"))std::cerr<<e.what()<<'\n';return false;}
}
double gamma_mix(double T,double rho,const Composition& c) {
  const double X=c.X[0],Y3=c.X[1],He=c.X[2],n=X+Y3/3+He/4,ye=X+2*Y3/3+He/2;
  return detail::ioffe::plasma(std::log(T),std::log(rho*ye/constants::amu),4.,2.).gami*(X+std::pow(2.,5./3)*(Y3/3+He/4))/n/std::pow(2.,5./3);
}
double ramp(double g){if(g<=140)return 0;if(g>=250)return 1;const double u=(g-140)/110;return u*u*u*(10+u*(-15+6*u));}
}
int main(){
  const auto base=production();auto window=base;window.interface_liquid_window=true;
  const std::tuple<double,double,double,double,double> cells[]={  // rho, T(334.9 K), X, Y3, Teff
      {1286.44,31637.9,.5166,.2667,302.},{1286.44,31637.9,.5166,.2667,286.},{1286.44,31637.9,.5166,.2667,272.},
      {1784.61,31651.2,.1986,1.688e-5,330.},{1784.61,31651.2,.1986,1.688e-5,326.}};
  for(auto [rho,T0,X,Y3,teff]:cells) {
    const double T=T0*std::pow(teff/334.9,2.05);const auto c=comp(X,Y3,1e-30);const double g=gamma_mix(T,rho,c);
    if(std::getenv("VERBOSE"))std::cerr<<"X "<<X<<" Teff "<<teff<<" Gamma_mix "<<g<<'\n';
    check(admitted(T,rho,c,window),"interface cell admitted by the window",g);
    if(X>.3&&teff<300)check(!admitted(T,rho,c,base),"default refuses beyond Gamma_mix 140",g);
    for(double s:{0.,1.}) {
      auto o=window;o.interface_latent_scale=s;
      const auto j=cold_helium_material_jets(T,rho,c,10,o);const auto r=helmholtz_response(T,rho,j[0]).state;
      check(r.cv>0&&r.chiRho>0&&r.P>0,"stable",g);
      constexpr double h=1e-4;
      auto energy=[&](double t){return helmholtz_response(t,rho,cold_helium_material_jets(t,rho,c,1,o)[0]).state.E;};
      const double cv=(energy(T*std::exp(h))-energy(T*std::exp(-h)))/(2*h*T);
      check(std::abs(cv/r.cv-1)<1e-5,"Cv equals dE/dT",cv/r.cv-1);
      auto pressure=[&](double d){return helmholtz_response(T,d,cold_helium_material_jets(T,d,c,1,o)[0]).state.P;};
      const double chi=(std::log(pressure(rho*std::exp(h)))-std::log(pressure(rho*std::exp(-h))))/(2*h);
      check(std::abs(chi/r.chiRho-1)<1e-5,"chiRho equals dlnP/dlnrho",chi/r.chiRho-1);
      // Composition force: the X channel equals the finite difference of F/T (He4 replaced).
      auto f=[&](double dx){auto d=c;d.X[0]+=dx;d.X[2]-=dx;return cold_helium_material_jets(T,rho,d,1,o)[0][0][0];};
      const double fx=(f(1e-6)-f(-1e-6))/2e-6;
      check(std::abs(fx-j[1][0][0])<1e-5*std::max(1.,std::abs(fx)),"composition derivative",fx-j[1][0][0]);
    }
    // The arm's energy is exactly -0.77 kT Gamma_mix/175 R(Gamma_mix) per ion: a heat release that saturates after the ramp.
    auto on=window;on.interface_latent_scale=1;
    const double e0=helmholtz_response(T,rho,cold_helium_material_jets(T,rho,c,1,window)[0]).state.E;
    const double e1=helmholtz_response(T,rho,cold_helium_material_jets(T,rho,c,1,on)[0]).state.E;
    const double n=X+Y3/3+(1-X-Y3)/4,expect=-.77/175*constants::R_gas*T*n*g*ramp(g);
    check(std::abs(e1-e0-expect)<1e-6*std::abs(e0)+1e-9*std::abs(expect)+(expect==0?1e-3:0),"latent energy",(e1-e0)/expect-1);
    if(std::getenv("VERBOSE")) {
      const double c0=helmholtz_response(T,rho,cold_helium_material_jets(T,rho,c,10,window)[0]).state.cv;
      const double c1=helmholtz_response(T,rho,cold_helium_material_jets(T,rho,c,10,on)[0]).state.cv;
      std::cerr<<"  latent energy "<<e1-e0<<" expected "<<expect<<" (E "<<e0<<"); Cv ratio s=1/s=0 "<<c1/c0<<"\n";}
  }
  // Captured mixed layer: a negligible tail of the smooth solid minimum
  // must not stop a supported liquid trial. Its retained derivatives agree
  // with the same potential, and appreciable unsupported freezing refuses.
  {
    const auto c=comp(.216741201327,1.75e-5,1e-30);
    constexpr double T=28242.3405984,rho=1755.5379078,h=1e-5;
    auto liquid=window;liquid.mixture_phase=false;liquid.deep_solid=false;
    liquid.max_helium_gamma=600;liquid.phase_model_branch=true;
    auto state=[&](double t,const ColdHeliumOptions& o) {
      return helmholtz_response(t,rho,cold_helium_material_jets(t,rho,c,10,o)[0]).state;
    };
    try {
      const auto a=state(T,window),b=state(T,liquid);
      check(std::abs(a.cv/b.cv-1)<1e-4,"bounded solid tail has negligible heat capacity",a.cv/b.cv-1);
      const double fd=(state(T*std::exp(h),window).E-state(T*std::exp(-h),window).E)/(2*h*T);
      check(std::abs(fd/a.cv-1)<1e-5,"tail retains thermodynamic derivative",fd/a.cv-1);
    }catch(const std::exception& e){++failures;std::cerr<<e.what()<<'\n';}
    bool refused=false;
    try{state(25000.,window);}catch(const std::domain_error&){refused=true;}
    check(refused,"appreciable unsupported cold phase still refuses",0);
  }
  // Dilute-H band bounds: flat 28 through the ultratrace range, 28 to 6e-4, joined to 8 at 1e-3.
  check(trace_hydrogen_quantum_bound(12,9.5e-5,1e-30,true,true,1e-8,true)==28,"band keeps the ultratrace ceiling flat",0);
  check(dilute_hydrogen_band_bound(8,5e-4,1e-30,true)==28&&dilute_hydrogen_band_bound(8,1e-3,1e-30,true)==8
        &&dilute_hydrogen_band_bound(8,5e-4,1e-30,false)==8&&dilute_hydrogen_band_bound(8,5e-4,1e-6,true)==8,"band bound",0);
  // Flag dependencies.
  {auto bad=production();bad.interface_liquid_window=true;bad.warm_liquid_mixture_coupling=false;
   check(!admitted(1.6e4,1286,comp(.5166,.2667,1e-30),bad),"window requires the mixture coupling",0);
   bad=production();bad.interface_latent_scale=.5;check(!admitted(3e4,1286,comp(.5166,.2667,1e-30),bad),"latent requires window",0);}
  std::cout<<"interface liquid: failures "<<failures<<'\n';
  return failures?1:0;
}

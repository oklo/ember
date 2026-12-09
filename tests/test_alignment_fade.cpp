// Core-join entropy-alignment fade (alignment_entropy_fade): warm join unchanged; below the fade the entropy
// offset is density-independent (a_ref) and adds no thermal pressure; jets stay derivative-consistent in the window.
#include "ember/cold_helium_base.hpp"
#include "ember/constants.hpp"
#include "ember/eos.hpp"
#include <cmath>
#include <iostream>
#include <limits>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
Composition comp(double X,double Z){auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;return c;}
}
int main(){
  // Synthetic warm source: the cold base plus a smooth, density- and temperature-dependent mismatch, so the
  // alignment carries a density-dependent entropy term a(rho).
  ColdHeliumOptions base;base.mixture_phase=true;base.deep_solid=true;base.liquid_continuation_gamma=200.;
  base.reduced_hydrogen_anharmonic=true;base.nonlinear_hhe_mixing=true;base.phase_liquid_gamma=600;base.ultratrace_hydrogen=1e-4;
  base.bc22_proton_extension=true;base.trace_quantum_extension=true;base.crystal_quantum_extension=true;base.warm_liquid_mixture_coupling=true;
  const ColdHeliumTable source=[&](double T,double rho,const Composition& c,std::size_t n) {
    auto j=cold_helium_material_jets(T,rho,c,n,base);
    const double lr=std::log(rho),lt=std::log(T),R=constants::R_gas;
    // add R*(3e-4 lr lt + 5e-6 lr^2)  (in F/T per gram), with its ln T / ln rho derivatives
    j[0][0][0]+=R*(3e-4*lr*lt+5e-6*lr*lr);j[0][1][0]+=R*3e-4*lr;j[0][0][1]+=R*(3e-4*lt+1e-5*lr);
    j[0][1][1]+=R*3e-4;j[0][0][2]+=R*1e-5;
    // A composition-dependent mismatch exercises the chemical derivatives
    // as well as the pressure/entropy matching.
    const double z=c.Z(),a=R*1e-4;
    j[0][0][0]+=a*z*z*lr;j[0][0][1]+=a*z*z;
    if(n>3){j[3][0][0]+=2*a*z*lr;j[3][0][1]+=2*a*z;}
    if(n>9){j[9][0][0]+=2*a*lr;j[9][0][1]+=2*a;}
    return j;
  };
  auto on=base;on.alignment_entropy_fade=1;
  const auto c=comp(0,.02);
  // 1. Warm join and above: identical.
  for(double T:{5e5,6e5,7.9e5})for(double rho:{2e4,5e4}){
    const auto a=cold_helium_joined_jets(source,T,rho,c,10,base),b=cold_helium_joined_jets(source,T,rho,c,10,on);
    check(a==b,"warm join unchanged",T);
  }
  // 2. Fully faded (T <= join_cold/10): entropy offset S_joined - S_cold is density-independent and the alignment
  //    adds no thermal pressure (d/dlnT of P/rho at fixed rho: f_r + f_Tr).
  for(double T:{4e4,2e4}){
    double s0=NAN;
    for(double rho:{5e3,2e4,5e4}){
      const auto j=cold_helium_joined_jets(source,T,rho,c,10,on),m=cold_helium_material_jets(T,rho,c,10,on);
      const double s=-(j[0][0][0]+j[0][1][0])+(m[0][0][0]+m[0][1][0]);
      if(std::isnan(s0))s0=s;
      check(std::abs(s-s0)<=1e-9*constants::R_gas,"faded entropy offset is density-independent",(s-s0)/constants::R_gas);
      const double dpt=(j[0][0][1]+j[0][1][1])-(m[0][0][1]+m[0][1][1]);
      check(std::abs(dpt)<=1e-9*constants::R_gas,"faded alignment adds no thermal pressure",dpt/constants::R_gas);
      const auto off=cold_helium_joined_jets(source,T,rho,c,10,base);
      const double dpt_off=(off[0][0][1]+off[0][1][1])-(m[0][0][1]+m[0][1][1]);
      check(std::abs(dpt_off)>1e-8*constants::R_gas,"(the unfaded alignment does add thermal pressure)",dpt_off/constants::R_gas);
    }
  }
  // 3. Window: E and Cv from the same jets (finite difference in ln T).
  double worst=0;
  for(double T:{6e4,1.2e5,2.5e5,4.5e5})for(double rho:{5e3,5e4}){
    const double h=1e-5;
    const auto st=helmholtz_response(T,rho,cold_helium_joined_jets(source,T,rho,c,1,on)[0]).state;
    const double ep=helmholtz_response(T*std::exp(h),rho,cold_helium_joined_jets(source,T*std::exp(h),rho,c,1,on)[0]).state.E,
        em=helmholtz_response(T*std::exp(-h),rho,cold_helium_joined_jets(source,T*std::exp(-h),rho,c,1,on)[0]).state.E;
    worst=std::max(worst,std::abs((ep-em)/(2*h*T)/st.cv-1));
  }
  check(worst<1e-5,"window Cv equals dE/dT",worst);
  // Chemical derivatives must also follow the same free energy in and
  // below the transition. Vary Z at fixed H and exchange mass with He4.
  double chem=0;
  for(double T:{2e4,1.2e5,4.5e5}) {
    const double dz=2e-5;
    const auto j=cold_helium_alignment_jets(source,T,2e4,c,10,on);
    const auto plus=cold_helium_alignment_jets(source,T,2e4,comp(0,.02+dz),4,on);
    const auto minus=cold_helium_alignment_jets(source,T,2e4,comp(0,.02-dz),4,on);
    chem=std::max(chem,std::abs((plus[0][0][0]-minus[0][0][0])/(2*dz)-j[3][0][0])/constants::R_gas);
    chem=std::max(chem,std::abs((plus[3][0][0]-minus[3][0][0])/(2*dz)-j[9][0][0])/constants::R_gas);
  }
  check(chem<1e-7,"chemical derivatives follow matching free energy",chem);
  // 4. Option validation.
  for(double bad:{.1,4.,-1.,std::numeric_limits<double>::quiet_NaN()}){auto o=on;o.alignment_entropy_fade=bad;bool refused=false;
    try{(void)cold_helium_joined_jets(source,1e5,2e4,c,1,o);}catch(const std::exception&){refused=true;}
    check(refused,"invalid fade width refused",bad);}
  std::cout<<"alignment fade: failures "<<failures<<" (window Cv worst "<<worst<<")\n";
  return failures?1:0;
}

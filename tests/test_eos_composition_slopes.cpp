#include "ember/eos_variable_metal.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>

using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* name,double value=0) {
  failures+=!ok;std::printf("[%s] %s (%.6g)\n",ok?"PASS":"FAIL",name,value);
}
template<class F>bool throws(F f){try{f();}catch(const std::exception&){return true;}return false;}
Composition composition(double H,double Y3,double Z) {
  auto c=solar_scaled(H,Z);c.basis=AbundanceBasis::baryon_mass;
  c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;return c;
}
// Ideal-gas thermal potential with quadratic composition dependence. Altering
// a distant H-rich plane must not change local thermal or chemical responses.
void fixture(const std::filesystem::path& dir,int disturbance) {
  std::filesystem::create_directories(dir);
  const std::array<double,4> zs{0,.005,.02,.04};
  const std::array<double,7> us{0,.3,.5,.7,.85,.95,1};
  const std::array<double,3> vs{0,.2,1};
  std::ofstream manifest(dir/"family.dat");
  manifest<<"EMBER_VARIABLE_METAL_HELMHOLTZ 1\nmetals 4 0 0.005 0.02 0.04\n"
          <<"hydrogen_share 7 0 0.3 0.5 0.7 0.85 0.95 1\nhelium3_share 3 0 0.2 1\n";
  for(std::size_t iz=0;iz<zs.size();++iz)for(std::size_t iu=0;iu<us.size();++iu)
    for(std::size_t iv=0;iv<vs.size();++iv) {
      const auto name=std::to_string(iz)+"-"+std::to_string(iu)+"-"+std::to_string(iv)+".dat";
      manifest<<std::quoted(name)<<'\n';
      std::ofstream f(dir/name);
      f<<std::setprecision(17)<<"EMBER_HELMHOLTZ 2\nsource \"analytic test\"\n"
       <<"composition_proxy \"none\"\nbasis baryon_mass\nmetal_inventory gs98\ncomposition";
      auto c=composition((1-zs[iz])*us[iu],(1-zs[iz])*(1-us[iu])*vs[iv],zs[iz]);
      c.X[2]=(1-zs[iz])*(1-us[iu])*(1-vs[iv]);
      for(std::size_t k=0;k<TABLE_NSPEC;++k)f<<' '<<c.X[k];
      f<<"\nlog_t 4 4.6 4.8 5 5.2\nlog_q 4 1.6 1.8 2 2.2\ndata\n";
      const double a=constants::R_gas*(1+.5*us[iu]+.2*us[iu]*us[iu]+.3*vs[iv]+.7*zs[iz]);
      for(int it=0;it<4;++it)for(int iq=0;iq<4;++iq) {
        const bool corner=it==1 && iq==2;
        const bool valid=!(disturbance==1 && iu==5 && corner)
                         && !(disturbance==2 && iu==2 && corner);
        const double shift=disturbance==1 && iu>=5?constants::R_gas*2:0;
        f<<valid<<' '<<(a+shift)*(1.6+.2*iq)*std::log(10.)<<' '<<a+shift<<" 0 0 0 0 0 0 0\n";
      }
    }
}
VariableMetalHelmholtzEos make(const std::filesystem::path& path) {
  using E=VariableMetalHelmholtzEos;
  return E(path,HelmholtzTableEos::Mixture::allow_documented_proxy,
      E::LowMetalInterpolation::cubic,{},false,{},E::IsotopeInterpolation::tabulated,
      E::CompositionSlopes::local_helium_side);
}
}
int main() {
  const auto dir=std::filesystem::temp_directory_path()/
      ("ember-composition-slopes-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  try {
    fixture(dir/"clean",0);fixture(dir/"distant",1);fixture(dir/"required",2);
    auto clean=make(dir/"clean/family.dat"),distant=make(dir/"distant/family.dat"),required=make(dir/"required/family.dat");
    VariableMetalHelmholtzEos::pack_binary(dir/"distant/family.dat",dir/"distant.bin");
    auto binary=make(dir/"distant.bin");
    const double T=std::pow(10.,4.87),rho=std::pow(10.,1.91+1.5*(4.87-6));
    const double Z=.017,v=.07,u=.73;
    const auto c=composition((1-Z)*u,(1-Z)*(1-u)*v,Z);
    const auto state=clean.eval(T,rho,c);
    const double a=constants::R_gas*(1+.5*u+.2*u*u+.3*v+.7*Z);
    const double prad=constants::a_rad*std::pow(T,4)/3;
    check(std::abs(state.P/(rho*T*a+prad)-1)<1e-10 &&
          std::abs(state.E/(1.5*T*a+3*prad/rho)-1)<1e-10,
          "quadratic composition preserves analytic pressure and energy");
    double isolation=0;
    auto compare=[&](const auto& other) {
      const auto x=clean.material_jets(T,rho,c,10),y=other.material_jets(T,rho,c,10);
      for(std::size_t k=0;k<10;++k)for(std::size_t i=0;i<4;++i)for(std::size_t j=0;j<4;++j)
        if(i+j<=3)isolation=std::max(isolation,std::abs(x[k][i][j]-y[k][i][j])/(1+std::abs(x[k][i][j])));
    };
    compare(distant);compare(binary);
    check(isolation<1e-12,"distant plane changes and a corner mask cannot alter local responses",isolation);
    check(throws([&]{required.validate_composition_domain(T,rho,c);}) &&
          throws([&]{required.eval(T,rho,c);}),"missing required plane remains refused");
    const auto potential=clean.composition_potential(T,rho,c);
    const auto heat=clean.composition_heat(T,rho,c);
    double derivatives=0;
    const double h=1e-6;
    for(std::size_t k=0;k<3;++k) {
      std::array<double,3> xyz{c.X[0],c.X[1],Z};xyz[k]+=h;
      const auto plus=composition(xyz[0],xyz[1],xyz[2]);xyz[k]-=2*h;
      const auto minus=composition(xyz[0],xyz[1],xyz[2]);
      const auto pp=clean.composition_potential(T,rho,plus),pm=clean.composition_potential(T,rho,minus);
      const auto hp=clean.composition_heat(T,rho,plus),hm=clean.composition_heat(T,rho,minus);
      derivatives=std::max(derivatives,std::abs((pp.phi-pm.phi)/(2*h)-potential.gradient[k])/constants::R_gas);
      for(std::size_t j=0;j<3;++j) {
        derivatives=std::max(derivatives,std::abs((pp.gradient[j]-pm.gradient[j])/(2*h)-potential.hessian[j][k])/
            (constants::R_gas+std::abs(potential.hessian[j][k])));
        derivatives=std::max(derivatives,std::abs((hp.exchange_enthalpy[j]-hm.exchange_enthalpy[j])/(2*h)-heat.enthalpy_partials[j][k+2])/
            (T*constants::R_gas+std::abs(heat.enthalpy_partials[j][k+2])));
      }
    }
    check(derivatives<1e-5,"composition forces and transported heat differentiate the same potential",derivatives);
    const auto tp=clean.eval(T*std::exp(h),rho,c),tm=clean.eval(T*std::exp(-h),rho,c);
    const auto rp=clean.eval(T,rho*std::exp(h),c),rm=clean.eval(T,rho*std::exp(-h),c);
    check(std::abs((tp.E-tm.E)/(2*h*T*state.cv)-1)<1e-6 &&
          std::abs((rp.E-rm.E)/(2*h)-state.P/rho*(1-state.chiT))/(T*state.cv)<1e-6,
          "heat capacity and the first law match independent thermal differences");
    double join=0;
    for(double unode:{.3,.5,.7,.85}) {
      const auto l=composition((1-Z)*(unode-1e-10),.01,Z),r=composition((1-Z)*(unode+1e-10),.01,Z);
      const auto p=clean.composition_potential(T,rho,l),q=clean.composition_potential(T,rho,r);
      join=std::max(join,std::abs(p.phi-q.phi)/constants::R_gas);
      for(std::size_t k=0;k<3;++k)join=std::max(join,std::abs(p.gradient[k]-q.gradient[k])/constants::R_gas);
    }
    check(join<1e-6,"potential and chemical forces are continuous across composition nodes",join);
  }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());++failures;}
  std::filesystem::remove_all(dir);
  return failures?1:0;
}

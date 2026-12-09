#include "ember/envelope_gibbs.hpp"
#include "ember/constants.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>

using namespace ember;
namespace {
void table(const std::filesystem::path& path,double lower,double upper,double particles,
           bool hole=false,double shift=0) {
  std::ofstream out(path);out<<std::setprecision(17)<<"EMBER_GIBBS_GAS_V1 3\n";
  const double p0=std::log(1e6),p1=std::log(1e18),t0=std::log(lower),t1=std::log(upper);
  auto axis=[&](double a,double b){out<<"8 ";for(int i=0;i<4;++i)out<<a<<' ';for(int i=0;i<4;++i)out<<b<<' ';out<<'\n';};
  axis(t0,t1);axis(p0,p1);out<<"16 ";
  // Greville coefficients reproduce an ideal monatomic gas exactly.
  for(int i=0;i<4;++i)for(int j=0;j<4;++j)
    out<<particles*((p0+(p1-p0)*j/3.)-2.5*(t0+(t1-t0)*i/3.))+shift<<' ';
  out<<"\n2 "<<t0<<' '<<t1<<"\n5 ";
  for(int j=0;j<5;++j)out<<p0+(p1-p0)*j/4.<<' ';out<<'\n';
  out<<(hole?"1 0 1 1 1 1 1 1 1 1\n":"1 1 1 1 1 1 1 1 1 1\n");
}
struct Top final : Atmosphere {
  AtmosphereState eval(double,double,const Composition&) const override {
    AtmosphereState s{};s.T=3e4;s.P=1e8;s.rho=.01;return s;
  }
  const char* name() const override{return "fixed boundary";}
};
struct Transparent final : Opacity {
  OpacityState eval(double,double,const Composition&) const override {OpacityState s{};s.kappa=1e-20;return s;}
  const char* name() const override{return "transparent layer";}
};
struct NegativeExpansion final : EnvelopeThermodynamics {
  State at_pressure(double,double,const Composition&,double& guess) const override {
    guess=std::log(.01);return {.01,1e8,-.2,-.1,1.};
  }
  double rho_from_PT(double,double,const Composition&,double=0) const override{return .01;}
};
}
int main() {
  int failed=0;
  auto check=[&](bool ok,const char* why) {std::cout<<(ok?"PASS ":"FAIL ")<<why<<'\n';failed+=!ok;};
  auto rejects=[&](auto&& f,const char* why) {bool caught=false;try{f();}catch(const std::domain_error&){caught=true;}check(caught,why);};
  const auto dir=std::filesystem::temp_directory_path()/
      ("ember-gibbs-test-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  std::filesystem::create_directory(dir);
  try {
    GibbsEnvelope::Files files{(dir/"h").string(),(dir/"he").string(),(dir/"hw").string(),(dir/"hew").string()};
    table(files.hydrogen,1000,1e6,1/1.00782503);
    table(files.helium,1000,1e6,1/4.00260325);
    table(files.hydrogen_warm,9000,2e6,1/1.00782503);
    table(files.helium_warm,1e5,2e6,1/4.00260325);
    GibbsEnvelope eos(files);
    auto c=solar_scaled(.99,0);c.basis=AbundanceBasis::baryon_mass;
    c[Species::He3]=.003;c[Species::He4]-=.003;
    const double gas_constant=constants::R_gas*(c.h1()+c[Species::He3]/3.+c[Species::He4]/4.);
    const double T=20000,P=1e10,rad=constants::a_rad*std::pow(T,4)/3.;
    const auto a=eos.evaluate(T,P,c);const double volume=gas_constant*T/(P-rad);
    check(std::abs(a.pressure.rho*volume-1)<2e-12,"atomic masses convert to the baryon convention");
    check(std::abs(a.pressure.delta-(1+4*rad/(P-rad)))<2e-12,"radiation enters thermal expansion once");
    check(std::abs(a.pressure.chiRho-(P-rad)/P)<2e-12,"radiation enters compressibility once");
    check(std::abs(a.energy-(1.5*gas_constant*T+3*rad*volume))/(gas_constant*T)<2e-12,
          "caloric energy includes gas and radiation");
    // Make photons important enough to expose double counting in a material
    // table, while checking the gas quantities against an independent ideal EOS.
    const double gas_T=1e6,gas_P=1e10;
    const double photon_P=constants::a_rad*std::pow(gas_T,4)/3.;
    const auto material=eos.evaluate_gas(gas_T,gas_P,c);
    const auto total=eos.evaluate(gas_T,gas_P+photon_P,c);
    const double gas_rho=gas_P/(gas_constant*gas_T);
    check(std::abs(material.pressure.rho/gas_rho-1)<2e-12,
          "gas entry point interprets its argument as gas pressure");
    check(std::abs(material.pressure.cp/(2.5*gas_constant)-1)<2e-12
          && std::abs(material.pressure.chiRho-1)<2e-12
          && std::abs(material.pressure.delta-1)<2e-12
          && std::abs(material.pressure.grad_ad-.4)<2e-12,
          "material responses match the ideal gas independently of radiation");
    check(std::abs(material.energy/(1.5*gas_constant*gas_T)-1)<2e-12,
          "material energy excludes photons");
    check(std::abs(total.pressure.rho/material.pressure.rho-1)<2e-12
          && std::abs((total.energy-material.energy)/(3*photon_P/gas_rho)-1)<2e-12
          && std::abs((total.entropy-material.entropy)/(4*photon_P/(gas_rho*gas_T))-1)<2e-12,
          "gas and total entry points differ by the analytic photon energy and entropy");
    constexpr double step=1e-4;
    const auto tp=eos.evaluate(T*std::exp(step),P,c),tm=eos.evaluate(T*std::exp(-step),P,c);
    const auto pp=eos.evaluate(T,P*std::exp(step),c),pm=eos.evaluate(T,P*std::exp(-step),c);
    check(std::abs((tp.entropy-tm.entropy)/(2*step)/a.pressure.cp-1)<1e-7,"Cp differentiates entropy at fixed pressure");
    const double entropy_pressure=(pp.entropy-pm.entropy)/(2*step);
    check(std::abs(entropy_pressure/(P*volume/T)+a.pressure.delta)<1e-7,"Maxwell relation matches density and entropy");
    check(std::abs(-entropy_pressure/a.pressure.cp/a.pressure.grad_ad-1)<1e-7,"adiabatic gradient differentiates the same entropy");
    for(double join:{9000.,1e5}) {
      const auto below=eos.evaluate(join*std::exp(-1e-8),P,c).pressure;
      const auto above=eos.evaluate(join*std::exp(1e-8),P,c).pressure;
      check(std::abs(above.cp/below.cp-1)<1e-6,"warm component join preserves heat capacity");
    }
    for(auto metals:{EnvelopeMetals::neutral,EnvelopeMetals::ionized}) {
      GibbsEnvelope mixture(files,metals);
      for(auto q:{std::array<double,4>{.7,3e-5,3e-5,.02},
                  {.5635,.1013,0,.02},{.171,.00053,0,.02},{0.,.4,0,0}}) {
        auto m=solar_scaled(q[0],q[3]);m.basis=AbundanceBasis::baryon_mass;
        m.metal_inventory=MetalInventory::gs98;m[Species::He3]=q[1];
        m[Species::H2]=q[2];m[Species::He4]-=q[1]+q[2];
        const double particles=m.mu_ions_inv()
            +(metals==EnvelopeMetals::ionized?m.Z()*m.metal_ion_moment(1):0);
        for(double temperature:{5000.,20000.,200000.}) {
          const double gas=constants::R_gas*particles;
          const double radiation=constants::a_rad*std::pow(temperature,4)/3;
          const double v=gas*temperature/(P-radiation);
          const auto s=mixture.evaluate(temperature,P,m);
          check(std::abs(s.pressure.rho*v-1)<3e-12,"H/He, D and GS98 metals preserve particle counts");
          check(std::abs(s.energy-(1.5*gas*temperature+3*radiation*v))/(gas*temperature)<3e-12,
                "full mixture has the ideal gas and photon energy");
          const auto hot=mixture.evaluate(temperature*std::exp(step),P,m);
          const auto cool=mixture.evaluate(temperature*std::exp(-step),P,m);
          const auto high=mixture.evaluate(temperature,P*std::exp(step),m);
          const auto low=mixture.evaluate(temperature,P*std::exp(-step),m);
          check(std::abs((hot.entropy-cool.entropy)/(2*step)/s.pressure.cp-1)<2e-7,
                "mixture heat capacity differentiates its entropy");
          check(std::abs((high.entropy-low.entropy)/(2*step)/(P*v/temperature)+s.pressure.delta)<2e-7,
                "mixture density and entropy obey the Maxwell relation");
        }
      }
    }
    // A continued ideal source must recover the independently known gas,
    // including thermodynamic derivatives and a smooth join.
    auto low_files=files;low_files.hydrogen_low_join=1000;low_files.helium_low_join=1000;
    GibbsEnvelope low_eos(low_files);
    for(double temperature:{300.,450.,999.,1001.}) {
      const double pressure=1e8;
      const auto q=low_eos.evaluate_gas(temperature,pressure,c);
      check(std::abs(q.pressure.rho/(pressure/(gas_constant*temperature))-1)<1e-6,
            "low-temperature continuation recovers ideal density");
      check(std::abs(q.pressure.cp/(2.5*gas_constant)-1)<1e-6 &&
            std::abs(q.pressure.grad_ad/.4-1)<1e-6,
            "low-temperature continuation recovers ideal heat and gradient");
      if(temperature>300.) {
        const auto up=low_eos.evaluate_gas(temperature*std::exp(step),pressure,c);
        const auto dn=low_eos.evaluate_gas(temperature*std::exp(-step),pressure,c);
        check(std::abs((up.entropy-dn.entropy)/(2*step)/q.pressure.cp-1)<1e-6,
              "continued heat capacity differentiates entropy");
      }
    }
    const auto below=low_eos.evaluate_gas(1000*std::exp(-1e-7),1e8,c);
    const auto above=low_eos.evaluate_gas(1000*std::exp(1e-7),1e8,c);
    check(std::abs(above.pressure.cp/below.pressure.cp-1)<1e-6 &&
          std::abs(above.pressure.chiRho/below.pressure.chiRho-1)<1e-6,
          "cold component join preserves response");
    rejects([&]{low_eos.evaluate_gas(299,1e8,c);},"cold continuation retains temperature floor");
    rejects([&]{low_eos.evaluate_gas(500,3.01e9,c);},"cold continuation retains pressure limit");
    auto extended_files=low_files;extended_files.cold_hydrogen_extension=true;
    GibbsEnvelope extended(extended_files);
    const auto untouched=extended.evaluate_gas(20000,1e10,c);
    const auto ordinary=low_eos.evaluate_gas(20000,1e10,c);
    check(untouched.energy==ordinary.energy && untouched.entropy==ordinary.entropy
          && untouched.pressure.rho==ordinary.pressure.rho
          && untouched.pressure.cp==ordinary.pressure.cp,
          "cold option preserves the warmer low-pressure source exactly");
    const auto admitted=extended.evaluate_gas(750,4e9,c);
    check(std::abs(admitted.pressure.rho/(4e9/(gas_constant*750))-1)<1e-6
          && std::abs(admitted.pressure.cp/(2.5*gas_constant)-1)<1e-6,
          "optional cold gas continuation preserves ideal thermodynamics");
    rejects([&]{low_eos.evaluate_gas(750,4e9,c);},"wider cold domain requires the option");
    rejects([&]{extended.evaluate_gas(599,4e9,c);},"wider pressure range retains its temperature floor");
    rejects([&]{extended.evaluate_gas(750,6.01e9,c);},"wider cold domain retains its pressure limit");
    rejects([&]{extended.evaluate_gas(20000,2e14,c);},"quantum H extension excludes unassessed mixtures");
    auto pure_h=solar_scaled(1.,0.);pure_h.basis=AbundanceBasis::baryon_mass;
    rejects([&]{extended.evaluate_gas(3999,2e14,pure_h);},"quantum H extension retains its temperature floor");
    auto bad=c;bad.basis=AbundanceBasis::atomic_mass;
    rejects([&]{eos.evaluate(T,P,bad);},"atomic mass input is not mistaken for baryon fractions");
    bad=solar_scaled(.7,.02);bad.basis=AbundanceBasis::baryon_mass;
    rejects([&]{eos.evaluate(T,P,bad);},"metals require an explicit approximation");
    bad=c;bad[Species::H2]=.001;bad[Species::H1]-=.001;
    rejects([&]{eos.evaluate(T,P,bad);},"deuterium outside the trace approximation is refused");
    rejects([&]{eos.evaluate(999,P,c);},"outside temperature coverage is refused");
    table(files.hydrogen_warm,9000,2e6,1/1.00782503,false,.01);
    rejects([&]{GibbsEnvelope discontinuous(files);},"discontinuous component joins are refused");
    table(files.hydrogen_warm,9000,2e6,1/1.00782503);
    table(files.hydrogen,1000,1e6,1/1.00782503,true);
    rejects([&]{GibbsEnvelope masked(files);masked.evaluate(4000,P,c);},"missing source cells cannot be interpolated across");
    auto helium=solar_scaled(0.,0.);helium.basis=AbundanceBasis::baryon_mass;
    GibbsEnvelope masked(files);
    check(std::isfinite(masked.evaluate(4000,P,helium).pressure.rho),
          "pure helium does not query an absent hydrogen source cell");
    Top top;Transparent transparent;NegativeExpansion negative;
    const double mass=.1*constants::Msun,radius=.1*constants::Rsun;
    EnvelopeAtmosphere envelope(top,transparent,negative,1.9,mass,.000001*mass,20);
    envelope.integration_tolerance(1e-7);
    envelope.integration_method(EnvelopeIntegration::sdirk2);
    const auto surface=envelope.from_photosphere(3000,radius,c);
    check(std::abs(surface.T_base/3e4-1)<1e-7 && surface.r_base<radius,
          "negative expansion with outward radiation integrates without convective transport");
    const double te=3000*std::sqrt(radius/surface.r_base),g=constants::G*mass/std::pow(surface.r_base,2);
    envelope.evaluation_threads(2);const auto boundary=envelope.eval(te,g,c);
    check(std::isfinite(boundary.dlnT_dlnTeff+boundary.dlnP_dlng),"parallel boundary derivatives use the same implicit integration");
  }catch(const std::exception& error){std::cerr<<error.what()<<'\n';++failed;}
  std::filesystem::remove_all(dir);return failed?1:0;
}

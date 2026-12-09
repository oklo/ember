#include "ember/metal_microscopic_transport.hpp"
#include "../src/bernoulli.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
using namespace ember;
namespace {
void check(bool ok,const char* message) {if(!ok)throw std::runtime_error(message);}
class Reference final:public MaterialEos {
 public:
  Reference() {
    options.mixture_phase=true;options.deep_solid=true;options.max_mixture_hydrogen=1;
    options.liquid_continuation_gamma=200;options.maximum_hydrogen_quantum=6;
    options.reduced_hydrogen_anharmonic=true;options.nonlinear_hhe_mixing=true;
    options.bc22_proton_extension=true;options.proton_exchange_extension=true;
  }
  std::array<HelmholtzJet,10> material_jets(double T,double rho,const Composition& c,std::size_t n)const override {
    return cold_helium_material_jets(T,rho,c,n,options);
  }
  void validate_composition_domain(double T,double rho,const Composition& c)const override {cold_helium_validate(T,rho,c,options);}
  const char* name()const override {return "analytic cold material test";}
 private:
  ColdHeliumOptions options;
};
template<class F>void refused(F call) {
  bool failed=false;
  try{call();}catch(const std::domain_error& e) {
    failed=std::string(e.what()).find("below the declared hot domain")!=std::string::npos;
    if(!failed)throw;
  }
  check(failed,"expected cold-domain refusal");
}
void same_heat(const MicroscopicHeatResponse& a,const MicroscopicHeatResponse& b) {
  check(std::isfinite(a.carried_luminosity) && a.carried_luminosity==b.carried_luminosity,"carried heat differs");
  check(std::isfinite(a.conductivity) && a.conductivity>0 && a.conductivity==b.conductivity,"conductivity differs");
  check(a.dcarried_lo==b.dcarried_lo && a.dcarried_hi==b.dcarried_hi,"heat derivatives differ");
  check(a.total_rate_enthalpy==b.total_rate_enthalpy && a.total_metal_rate_enthalpy==b.total_metal_rate_enthalpy,"enthalpy differs");
}
}
int main(int argc,char**argv)try {
  const char* file=argc>1?argv[1]:std::getenv("EMBER_COLLISION_TABLE");
  if(!file)return 77;
  Reference eos;
  ScreenedCollisionTransport collisions(file,ScreenedCollisionTransport::ElectronPairs::degenerate_limit);
  ScreenedMetalMicroscopicTransport selected(eos,collisions,true,30000,{true,true,true},true);
  ScreenedMetalMicroscopicTransport untouched(eos,collisions,true,30000,{true,true,true},true);
  ScreenedMetalMicroscopicTransport control(eos,collisions,true,15000,{true,true,true},true);
  Composition a=solar_scaled(1e-4,1e-12);a.basis=AbundanceBasis::baryon_mass;a.metal_inventory=MetalInventory::gs98;
  a.X[1]=4e-7;a.X[2]-=a.X[1];Composition b=a;b.X[0]*=1.001;b.X[2]-=b.X[0]-a.X[0];
  Point lo{std::log(1e9),std::log(1010.),std::log(29000.),0};
  Point hi{std::log(1.001e9),std::log(1005.),std::log(28990.),0};
  auto run=[&](const ScreenedMetalMicroscopicTransport& m) {return metal_microscopic_face(m,0,1e30,1.001e30,lo,a,hi,b,true);};
  refused([&]{run(selected);});selected.use_cold_domain(15000);
  const auto actual=run(selected),expected=run(control);
  same_heat(actual,expected);
  check(actual.species.rate==expected.species.rate && actual.species.dleft==expected.species.dleft
      && actual.species.dright==expected.species.dright,"species response differs");
  for(double x:actual.species.rate)check(std::isfinite(x),"nonfinite species rate");
  same_heat(selected.heat(0,1e30,1.001e30,lo,a,hi,b,true),control.heat(0,1e30,1.001e30,lo,a,hi,b,true));
  same_heat(selected.heat_with_total_metal_rate(0,1e30,1.001e30,lo,a,hi,b,actual.species.rate,true),
      control.heat_with_total_metal_rate(0,1e30,1.001e30,lo,a,hi,b,actual.species.rate,true));
  refused([&]{run(untouched);});
  for(auto [T,rho]:{std::pair{14999.,600.},std::pair{15000.,599.},std::pair{30000.,600.},
      std::pair{std::numeric_limits<double>::quiet_NaN(),600.},std::pair{15000.,std::numeric_limits<double>::infinity()}}) {
    bool invalid=false;try{selected.use_cold_domain(T,rho);}catch(const std::domain_error&){invalid=true;}
    check(invalid,"invalid settings admitted");
  }
  same_heat(run(selected),expected); // Failed setters leave the provider intact.
  auto saved=lo;lo.lnrho=std::log(599.);refused([&]{run(selected);});lo=saved;
  lo.lnT=std::log(14999.);refused([&]{run(selected);});lo=saved;
  auto original=a;a[Species::Zrest]+=1e-7;a.X[2]-=1e-7;refused([&]{run(selected);});a=original;
  a[Species::H2]=1e-12;a.X[2]-=1e-12;refused([&]{run(selected);});a=original;
  // Metals separated across a face can have a representable flux and
  // Jacobian even when the raw chemical curvature on one side overflows.
  auto trace_left=solar_scaled(1e-4,1e-42),trace_right=solar_scaled(1.001e-4,3e-302);
  for(auto* q:{&trace_left,&trace_right}) {
    q->basis=AbundanceBasis::baryon_mass;q->metal_inventory=MetalInventory::gs98;
    q->X[1]=4e-7;q->X[2]-=q->X[1];
  }
  auto trace_run=[&](const auto& m,const Composition& right,bool derivatives) {
    return metal_microscopic_face(m,2,1e30,1.001e30,lo,trace_left,hi,right,derivatives);
  };
  const auto trace=trace_run(selected,trace_right,true);
  constexpr double h=1e-3;
  auto up=trace_right,down=trace_right;
  for(unsigned j=3;j<8;++j){up.X[j]*=std::exp(h);down.X[j]*=std::exp(-h);}
  const auto plus=trace_run(selected,up,false),minus=trace_run(selected,down,false);
  for(unsigned k=0;k<3;++k) {
    for(unsigned j=0;j<3;++j)check(std::isfinite(trace.species.dleft[k][j])
        && std::isfinite(trace.species.dright[k][j]),"trace species derivative overflow");
    const double fd=(plus.species.rate[k]-minus.species.rate[k])/(2*h);
    const double ad=trace.species.dright[k][2]*trace_right.Z();
    if(k==2)check(std::abs(fd-ad)<=2e-5*std::max(std::abs(fd),std::abs(ad)),"trace logarithmic derivative differs");
  }
  selected.use_eos_taylor(1e-4,true);
  trace_run(selected,trace_right,true);
  auto near=trace_right;for(unsigned j=3;j<8;++j)near.X[j]*=1+1e-5;
  const auto reused=trace_run(selected,near,true),exact=trace_run(control,near,true);
  for(unsigned k=0;k<3;++k) {
    check(std::isfinite(reused.species.rate[k]),"trace cache produced nonfinite flux");
    check(std::abs(reused.species.rate[k]-exact.species.rate[k])
        <=1e-7*std::max(std::abs(reused.species.rate[k]),std::abs(exact.species.rate[k])),"trace cache flux differs");
  }
  check(selected.eos_reuse_statistics().hits>0,"trace cache not exercised");
  // The optional cold trace approximation preserves stored compositions
  // and conduction, disables only microscopic metal drift, and is local
  // to the selected provider. A resolved metal fraction is unchanged.
  const auto saved_left=trace_left,saved_right=trace_right;
  selected.use_cold_trace_metal_cutoff(1e-12);
  const auto passive=trace_run(selected,trace_right,true);
  check(passive.species.rate[2]==0,"cold trace metal drift not disabled");
  check(passive.species.dleft[2]==MetalSpeciesVector{}
      && passive.species.dright[2]==MetalSpeciesVector{},"passive metal derivatives not zero");
  check(passive.conductivity==trace.conductivity,"passive traces changed conductivity");
  check(trace_left==saved_left && trace_right==saved_right,"trace approximation changed inventory");
  for(unsigned k=0;k<2;++k)
    check(std::abs(passive.species.rate[k]-trace.species.rate[k])
        <1e-10*std::abs(trace.species.rate[k]),"trace omission changed H/He drift");
  same_heat(run(selected),expected); // Both Z equal cutoff: ordinary transport.
  check(trace_run(control,trace_right,true).species.rate==trace.species.rate,"provider settings leaked");
  const auto cold_lo=lo,cold_hi=hi;lo.lnT=std::log(31000.);hi.lnT=std::log(30990.);
  same_heat(trace_run(selected,trace_right,true),trace_run(control,trace_right,true));
  check(trace_run(selected,trace_right,true).species.rate==trace_run(control,trace_right,true).species.rate,
      "trace cutoff changed warmer transport");
  lo=cold_lo;hi=cold_hi;
  const auto p0=selected.heat_with_total_metal_rate(2,1e30,1.001e30,lo,trace_left,hi,trace_right,{},false);
  const auto p1=selected.heat_with_total_metal_rate(2,1e30,1.001e30,lo,trace_left,hi,trace_right,{0,0,1e12},false);
  check(std::abs((p1.carried_luminosity-p0.carried_luminosity)/1e12-p0.total_metal_rate_enthalpy)
      <1e-10*std::abs(p0.total_metal_rate_enthalpy),"supplied metal mixing heat was removed");
  for(double bad:{-1.,1.001e-12,std::numeric_limits<double>::quiet_NaN()}) {
    bool invalid=false;try{selected.use_cold_trace_metal_cutoff(bad);}catch(const std::domain_error&){invalid=true;}
    check(invalid,"invalid trace cutoff admitted");
  }
  selected.use_cold_trace_metal_cutoff(0);
  check(trace_run(selected,trace_right,true).species.rate==trace.species.rate,"disabling trace approximation changes flux");
  selected.use_cold_domain(0);refused([&]{run(selected);});
  // The separate envelope approximation does not change stored species or
  // conductivity, and applies only when both endpoints meet its bounds.
  trace_left=solar_scaled(.995,4e-10);trace_right=solar_scaled(.9951,3e-10);
  for(auto* q:{&trace_left,&trace_right}) {
    q->basis=AbundanceBasis::baryon_mass;q->metal_inventory=MetalInventory::gs98;
    q->X[1]=.001;q->X[2]-=.001;
  }
  lo.lnT=std::log(130000.);hi.lnT=std::log(129990.);
  const auto before_left=trace_left,before_right=trace_right;
  const auto envelope_full=trace_run(selected,trace_right,true);
  selected.use_envelope_trace_metal_cutoff(1e-9);
  const auto envelope_passive=trace_run(selected,trace_right,true);
  check(envelope_full.species.rate[2]!=0 && envelope_passive.species.rate[2]==0,
      "envelope trace drift not disabled");
  check(envelope_passive.species.dleft[2]==MetalSpeciesVector{}
      && envelope_passive.species.dright[2]==MetalSpeciesVector{},"envelope trace derivatives not zero");
  check(envelope_passive.conductivity==envelope_full.conductivity,"envelope cutoff changed conductivity");
  check(trace_left==before_left && trace_right==before_right,"envelope cutoff changed inventory");
  const auto eh0=selected.heat_with_total_metal_rate(2,1e30,1.001e30,lo,trace_left,hi,trace_right,{},false);
  const auto eh1=selected.heat_with_total_metal_rate(2,1e30,1.001e30,lo,trace_left,hi,trace_right,{0,0,1e12},false);
  check(std::abs((eh1.carried_luminosity-eh0.carried_luminosity)/1e12-eh0.total_metal_rate_enthalpy)
      <1e-10*std::abs(eh0.total_metal_rate_enthalpy),"envelope cutoff removed macroscopic metal heat");
  for(int boundary=0;boundary<3;++boundary) {
    trace_left=before_left;trace_right=before_right;lo.lnT=std::log(130000.);
    if(boundary==0){trace_left.X[2]+=trace_left.X[0]-.99;trace_left.X[0]=.99;}
    if(boundary==1)lo.lnT=std::log(300000.);
    if(boundary==2){const double z=trace_right.Z();for(unsigned j=3;j<8;++j)trace_right.X[j]*=1e-8/z;trace_right.X[2]-=1e-8-z;}
    same_heat(trace_run(selected,trace_right,true),trace_run(control,trace_right,true));
    check(trace_run(selected,trace_right,true).species.rate==trace_run(control,trace_right,true).species.rate,
        "envelope cutoff crossed an endpoint bound");
  }
  for(double bad:{-1.,1.001e-8,std::numeric_limits<double>::quiet_NaN()}) {
    bool invalid=false;try{selected.use_envelope_trace_metal_cutoff(bad);}catch(const std::domain_error&){invalid=true;}
    check(invalid,"invalid envelope cutoff admitted");
  }
  trace_left=before_left;trace_right=before_right;lo.lnT=std::log(130000.);
  selected.use_envelope_trace_metal_cutoff(0);
  same_heat(trace_run(selected,trace_right,true),envelope_full);
  check(trace_run(selected,trace_right,true).species.rate==envelope_full.species.rate,
      "disabling envelope cutoff changes species flux");
  for(double x:{-800.,-50.,-1.,-1e-6,0.,1e-6,1.,50.,800.}) {
    const auto b=detail::bernoulli(x),opposite=detail::bernoulli(-x);
    check(std::isfinite(b.value) && b.value>=0 && std::isfinite(b.derivative),"invalid fitted weight");
    check(std::abs(opposite.value-b.value-x)<2e-13*std::max(1.,std::abs(x)),"fitted weight equilibrium identity");
    const double delta=1e-5*std::max(1.,std::abs(x));
    const double fd=(detail::bernoulli(x+delta).value-detail::bernoulli(x-delta).value)/(2*delta);
    check(std::abs(fd-b.derivative)<1e-8*std::max(1.,std::abs(fd)),"fitted weight derivative");
  }
  selected.use_eos_taylor(0);
  trace_left=solar_scaled(1e-4,4e-10);trace_right=solar_scaled(1.001e-4,3e-15);
  for(auto* q:{&trace_left,&trace_right}) {
    q->basis=AbundanceBasis::baryon_mass;q->metal_inventory=MetalInventory::gs98;
    q->X[1]=4e-7;q->X[2]-=q->X[1];
  }
  lo.lnT=std::log(130000.);hi.lnT=std::log(129900.);
  const auto centered=trace_run(selected,trace_right,true);
  selected.use_exponential_metal_flux(true);
  const auto fitted=trace_run(selected,trace_right,true);
  check(fitted.species.rate[0]==centered.species.rate[0]
      && fitted.species.rate[1]==centered.species.rate[1],"fitted metal row changed H/He flux");
  check(fitted.species.rate[2]!=centered.species.rate[2],"fitted metal row was not exercised");
  check(fitted.conductivity==centered.conductivity,"fitted metal row changed conductivity");
  const auto heat=selected.heat(2,1e30,1.001e30,lo,trace_left,hi,trace_right,false);
  const auto carried=selected.heat_with_total_metal_rate(2,1e30,1.001e30,lo,trace_left,hi,trace_right,fitted.species.rate,false);
  const double heat_scale=std::max(1.,std::abs(fitted.carried_luminosity));
  check(std::abs(heat.carried_luminosity-fitted.carried_luminosity)<1e-12*heat_scale
      && std::abs(carried.carried_luminosity-fitted.carried_luminosity)<1e-12*heat_scale,
      "fitted flux and heat use different rates");
  constexpr double difference=1e-4;
  for(bool left:{false,true}) {
    auto& endpoint=left?trace_left:trace_right;const auto saved_endpoint=endpoint;
    auto shifted=[&](double offset) {
      endpoint=saved_endpoint;
      for(unsigned k=3;k<8;++k)endpoint.X[k]*=std::exp(offset);
      endpoint.X[2]+=saved_endpoint.Z()-endpoint.Z();
      return trace_run(selected,trace_right,false).species.rate[2];
    };
    const double positive=shifted(difference),negative=shifted(-difference);endpoint=saved_endpoint;
    const double fd=(positive-negative)/(2*difference);
    const double ad=(left?fitted.species.dleft[2][2]:fitted.species.dright[2][2])*endpoint.Z();
    check(std::abs(fd-ad)<2e-4*std::max(std::abs(fd),std::abs(ad)),"fitted abundance derivative differs");
  }
  const auto saved_point=lo;
  lo.lnT+=difference;const double heat_plus=trace_run(selected,trace_right,false).carried_luminosity;
  lo=saved_point;lo.lnT-=difference;const double heat_minus=trace_run(selected,trace_right,false).carried_luminosity;lo=saved_point;
  const double heat_fd=(heat_plus-heat_minus)/(2*difference),heat_ad=fitted.dcarried_lo[2];
  check(std::abs(heat_fd-heat_ad)<2e-4*std::max(std::abs(heat_fd),std::abs(heat_ad)),"fitted heat derivative differs");
  hi=lo;const auto equilibrium=trace_run(selected,trace_left,true);
  check(equilibrium.species.rate==MetalSpeciesVector{},"fitted equilibrium carries species");
  selected.use_exponential_metal_flux(false);
  std::cout<<"Cold option preserves complete physical fluxes and derivatives; providers remain independent.\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

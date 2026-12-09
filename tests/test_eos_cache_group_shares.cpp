// The transport EOS Taylor cache must not reuse a response across a pure metal-group share change: the composition
// potential and enthalpy depend on the shares, which its (lnT, lnrho, X, He3, Z) coordinates do not span.
#include "ember/eos_variable_metal.hpp"
#include "ember/metal_microscopic_transport.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
using namespace ember;
namespace {
void check(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
Composition material(double X,double Z,std::array<double,4> shares) {
  auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[1]=1e-5;c.X[2]-=c.X[1];c.cn_molality=initial_gs98_cn(c);c=explicit_cn_material(c);c.inert_group_shares=shares;return c;
}
}
int main(int argc,char** argv)try {
  const char* family=argc>1?argv[1]:std::getenv("EMBER_COLD_HELIUM_FAMILY");
  const char* table=argc>2?argv[2]:std::getenv("EMBER_COLLISION_TABLE");
  if(!family || !table)return 77;
  ColdHeliumOptions o;o.mixture_phase=true;o.liquid_continuation_gamma=200;o.dense_transition=true;
  VariableMetalHelmholtzEos eos(family,HelmholtzTableEos::Mixture::allow_documented_proxy,
      VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,o,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
  ScreenedCollisionTransport collisions(table);
  ScreenedMetalMicroscopicTransport cached(eos,collisions,true,5e4),exact(eos,collisions,true,5e4);
  cached.use_eos_taylor(1e-4,false);
  const Point lo{std::log(5e10),std::log(30.),std::log(3e6),1e31},hi{std::log(5.01e10),std::log(29.8),std::log(2.99e6),1e31};
  const auto a=material(.35,.03,{.45,.10,.30,.15}),b=material(.351,.0299,{.45,.10,.30,.15});
  auto a2=a,b2=b;a2.inert_group_shares={.50,.10,.25,.15};b2.inert_group_shares={.50,.10,.25,.15};
  auto face=[&](const ScreenedMetalMicroscopicTransport& t,const Composition& l,const Composition& r){
    return metal_microscopic_face(t,3,1e30,1.001e30,lo,l,hi,r,true);};
  (void)face(cached,a,b);                                   // populate the cache at the original shares
  const auto changed=face(cached,a2,b2),truth=face(exact,a2,b2),original=face(exact,a,b);
  double shift=0,error=0,scale=0;
  for(std::size_t k=0;k<3;++k) {
    scale=std::max(scale,std::abs(truth.species.rate[k]));
    shift=std::max(shift,std::abs(truth.species.rate[k]-original.species.rate[k]));
    error=std::max(error,std::abs(changed.species.rate[k]-truth.species.rate[k]));
  }
  std::cout<<"share-induced relative flux change "<<shift/scale<<", cached-minus-exact "<<error/scale<<'\n';
  check(shift>1e-6*scale,"test composition change does not alter the flux; the test would not detect stale reuse");
  check(error<=1e-12*scale,"cached transport reused a response across a metal-group share change");
  check(changed.total_metal_rate_enthalpy==truth.total_metal_rate_enthalpy,"cached metal enthalpy differs after a share change");
  // Ordinary reuse at unchanged metadata remains available.
  const auto hits=cached.eos_reuse_statistics().hits;
  auto a3=a2;a3.X[0]*=1+1e-6;a3.X[2]-=a3.X[0]-a2.X[0];
  (void)face(cached,a3,b2);
  check(cached.eos_reuse_statistics().hits>hits,"cache no longer reuses at unchanged metadata");
  std::cout<<"EOS cache keyed on metal-group shares and material conventions.\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

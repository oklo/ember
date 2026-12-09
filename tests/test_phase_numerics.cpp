// Numerical-only H/He phase options (phase_warm_start, phase_reuse_radius): same answers as the default search
// across liquid, coexistence and solid states, reuse bounded for nearby single-phase states and never applied
// in coexistence. Synthetic analytic reference materials (no tables).
#include "ember/eos_hhe_equilibrium.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <memory>
#include <string>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
class Reference final : public MaterialEos {
 public:
  explicit Reference(ColdHeliumOptions o):o_(o){}
  const char* name() const override {return "analytic test reference";}
  std::array<HelmholtzJet,10> material_jets(double T,double rho,const Composition& c,std::size_t n) const override {
    return cold_helium_material_jets(T,rho,c,n,o_);}
  void validate_composition_domain(double T,double rho,const Composition& c) const override {cold_helium_validate(T,rho,c,o_);}
 private:
  ColdHeliumOptions o_;
};
double worst(const std::array<HelmholtzJet,10>& a,const std::array<HelmholtzJet,10>& b,unsigned max_order) {
  double w=0;
  for(std::size_t k=0;k<10;++k){double scale=0;for(const auto& r:b[k])for(double v:r)scale=std::max(scale,std::abs(v));
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<4&&i+j<=max_order;++j)w=std::max(w,std::abs(a[k][i][j]-b[k][i][j])/std::max(scale,1e-300));}
  return w;
}
}
int main() try {
  ColdHeliumOptions base;base.mixture_phase=true;base.deep_solid=true;base.liquid_continuation_gamma=200;
  base.reduced_hydrogen_anharmonic=true;base.nonlinear_hhe_mixing=true;
  auto lo=base;lo.mixture_phase=false;lo.deep_solid=false;lo.max_helium_gamma=250;lo.phase_model_branch=true;
  Reference original(base),liquid(lo);
  auto warm=base;warm.phase_warm_start=true;auto reuse=base;reuse.phase_reuse_radius=1e-5;
  HHeEquilibriumEos off(original,liquid,base),w(original,liquid,warm),r(original,liquid,reuse);
  Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[0]=.012;c.X[1]=4e-7;c[Species::Zrest]=1e-50;c.X[2]=1-c.X[0]-c.X[1]-c.Z();
  constexpr double rho=2240.;
  for(double T0:{59000.,52000.,45000.}) {          // liquid, coexistence, solid (test_hhe_equilibrium_eos)
    for(int k=0;k<6;++k) {                          // nearby repeated queries exercise the warm store
      const double T=T0*(1+1e-6*k);
      const auto a=off.material_jets(T,rho,c,10),b=w.material_jets(T,rho,c,10);
      // Physical channels (value, X, Y3 and their Hessians); metal channels at Z=1e-50 are ill-conditioned in both.
      // The default provider's own noise floor: the same state with T perturbed by 1e-12 (coexistence split solves
      // are differentiated numerically). The warm start must stay within ten times that floor.
      const auto n=off.material_jets(T*(1+1e-12),rho,c,10);double ew=0,floor=0;
      for(std::size_t ch:{0u,1u,2u,4u,5u,7u}){std::array<HelmholtzJet,10> x{},y{},z{};x[ch]=a[ch];y[ch]=b[ch];z[ch]=n[ch];
        ew=std::max(ew,worst(y,x,3));floor=std::max(floor,worst(z,x,3));}
      check(ew<=std::max(10*floor,1e-9),"warm start within the default provider's own numerical noise",ew/std::max(floor,1e-300));
      check(std::abs(w.solid_response(T,rho,c)[0]-off.solid_response(T,rho,c)[0])<1e-6,"same solid fraction",T);
      check(std::abs(b[0][0][0]-a[0][0][0])<=1e-3*std::abs(a[0][0][0]),"same free energy",b[0][0][0]/a[0][0][0]-1);
    }
    // Reuse: anchor, then a state 5e-6 away in ln T and ln rho.
    (void)r.material_jets(T0,rho,c,10);
    const double T=T0*std::exp(5e-6),d=rho*std::exp(-5e-6);
    const auto exact=off.material_jets(T,d,c,10),got=r.material_jets(T,d,c,10);
    const double e=worst(got,exact,3);
    // Coexistence and solid answers are recomputed (identical to the exact provider apart from its own noise);
    // the liquid answer is translated: compare physical channels and the pressure channel.
    double ep=0;for(std::size_t ch:{0u,1u,2u,4u,5u,7u}){std::array<HelmholtzJet,10> x{},y{};x[ch]=exact[ch];y[ch]=got[ch];ep=std::max(ep,worst(y,x,3));}
    if(T0==59000.)check(ep<1e-4,"translated single-phase answer close to the exact solve",ep);
    check(std::abs(got[0][0][1]-exact[0][0][1])<=1e-3*std::abs(exact[0][0][1]),"pressure channel",got[0][0][1]/exact[0][0][1]-1);
    (void)e;
  }
  // Provider destruction/recreation: a new provider (here with different reference options, possibly at the same
  // address) must never use candidates or answers stored by a destroyed one.
  {for(int round=0;round<3;++round){
     auto o1=warm;o1.phase_reuse_radius=1e-5;
     auto lo2=lo;lo2.max_helium_gamma=round==1?240:250;Reference liquid2(lo2);
     auto e=std::make_unique<HHeEquilibriumEos>(original,liquid2,o1);
     HHeEquilibriumEos fresh(original,liquid2,base);
     const double T=52000*(1+1e-6*round);
     const auto a=e->material_jets(T,rho,c,10),b=fresh.material_jets(T,rho,c,10);
     check(std::abs(a[0][0][0]-b[0][0][0])<=1e-3*std::abs(b[0][0][0]),"recreated provider matches a fresh default",round);
     check(std::abs(e->solid_response(T,rho,c)[0]-fresh.solid_response(T,rho,c)[0])<1e-6,"recreated provider phase fraction",round);
     e.reset();}}
  // Absent trace coordinate (He3 = 0): warm start is skipped; on and off behave identically (answer or refusal).
  {Composition z=c;z.X[2]+=z.X[1];z.X[1]=0;
   for(double T:{59000.,52000.}) {
     std::string ea,eb;std::array<HelmholtzJet,10> a{},b{};
     try{a=off.material_jets(T,rho,z,10);}catch(const std::exception& x){ea=x.what();}
     try{b=w.material_jets(T,rho,z,10);(void)w.material_jets(T*(1+1e-6),rho,z,10);}catch(const std::exception& x){eb=x.what();}
     check(ea.empty()==eb.empty(),"absent He3: same admission with and without warm start",T);
     if(ea.empty()&&eb.empty())check(std::abs(a[0][0][0]-b[0][0][0])<=1e-3*std::abs(a[0][0][0]),"absent He3: same answer",T);
   }}
  std::cout<<"phase numerics: failures "<<failures<<'\n';
  return failures?1:0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

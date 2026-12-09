// Li-7 trace diagnostic: published rates, history persistence and scope.
// 1. Bare quadrature rate vs the analytic nonresonant Gamow-peak expression for constant S
//    (Clayton 1968 / Fowler et al. 1967 form: NA<sv> = 7.8327e9 (Z1Z2/(mu T9^2))^(1/3) S_eff exp(-tau),
//    tau = 4.2487 (Z1^2 Z2^2 mu / T9)^(1/3), S_eff = S0 (1 + 5/(12 tau)), S in MeV b, mu in u (Iliadis 2007 eq. 3.92)).
// 2. Depletion e-folding times at representative fully convective core states (printed, not asserted).
#include "ember/nuclear.hpp"
#include "ember/composition.hpp"
#include "ember/lithium.hpp"
#include <fstream>
#include <cstdio>
#include <cmath>
using namespace ember;
int main() {
  const double m1=1.00782503207,m2=lithium7_atomic_mass,mu=m1*m2/(m1+m2);
  int fail=0;
  for(double T:{1.5e6,2e6,2.5e6,3e6,4e6,6e6}) {
    const double T9=T*1e-9,tau=4.2487*std::cbrt(9*mu/T9);
    const double E0=1.2204e-3*std::cbrt(9*mu*std::pow(T*1e-6,2));   // Gamow peak, MeV
    const double SE0=.053+.213*E0-.336*E0*E0;                       // Lamia 2012 eq. 5 at E0, MeV b
    const double analytic=7.8327e9*std::cbrt(3/(mu*T9*T9))*SE0*(1+5/(12*tau))*std::exp(-tau);
    const auto q=pp_bare_rate(T,PPReaction::lithium7_p,PPRates::solar_fusion_iii);
    const double rel=q.molar_rate/analytic-1;
    std::printf("T=%.2e  quadrature=%.6e  analytic=%.6e  rel=%+.3e  dlnr/dlnT=%.3f (tau/3-2/3=%.3f)\n",T,q.molar_rate,analytic,rel,q.dlnrate_dlnT,tau/3-2./3);
    if(!(std::abs(rel)<0.02))fail=1;
  }
  // 3. Published-rate comparison: Caughlan & Fowler 1988 (ADNDT 40, 283) tabulated 7Li(p,a)4He,
  //    which embodies an older S(0) and energy slope; ours uses Lamia 2012 eq. 5, S(E)=53+213E-336E^2 keV b.
  const double cf88[][2]={{0.0015,0},{0.002,2.49e-19},{0.003,9.41e-16},{0.004,1.68e-13},{0.005,6.70e-12},{0.006,1.11e-10}};
  for(auto& row:cf88) {
    if(row[1]==0)continue;
    const auto q=pp_bare_rate(row[0]*1e9,PPReaction::lithium7_p,PPRates::solar_fusion_iii);
    const double ratio=q.molar_rate/row[1];
    std::printf("CF88 T9=%.4f  ours/CF88=%.4f\n",row[0],ratio);
    if(!(ratio>0.90 && ratio<1.10))fail=1;   // CF88 vs Lamia 2012: different S(0) and slope; +/-10% covers S(0)=53+/-5 plus ~10% normalization systematics
  }
  // 4. Sidecar handling: absent -> false; a partial history keeps its origin through
  //    write -> read; corrupted, out-of-range or age-mismatched data throws.
  const std::string base="ember_li_fixture_checkpoint";
  std::remove((base+".lithium").c_str());
  LithiumDiagnostic d;
  if(read_lithium_sidecar(base,1.0,d)) {std::puts("FAIL absent sidecar read as present");fail=1;}
  d.complete=false;d.origin_age=5.0;d.log_ratio=-0.5;write_lithium_sidecar(base,7.0,d);   // partial history begun at 5 s
  LithiumDiagnostic e;
  if(!read_lithium_sidecar(base,7.0,e) || e.log_ratio!=-0.5 || e.complete || e.origin_age!=5.0) {std::puts("FAIL partial-origin round trip");fail=1;}
  write_lithium_sidecar(base,9.0,e);LithiumDiagnostic f;   // a second restart keeps the partial origin
  if(!read_lithium_sidecar(base,9.0,f) || f.complete || f.origin_age!=5.0) {std::puts("FAIL origin lost on second restart");fail=1;}
  auto throws=[&](const char* text,double age) {
    {std::ofstream bad(base+".lithium");bad<<text;}
    bool t=false;LithiumDiagnostic x;try{read_lithium_sidecar(base,age,x);}catch(const std::runtime_error&){t=true;}
    return t;
  };
  if(!throws("GARBAGE 9\n",2.0)){std::puts("FAIL corrupted header accepted");fail=1;}
  if(!throws("EMBER_LITHIUM_DIAGNOSTIC 3\n2 -0.5 0\n",2.0)){std::puts("FAIL truncated record accepted");fail=1;}
  if(!throws("EMBER_LITHIUM_DIAGNOSTIC 3\n2 0.5 0 0 0 0 1 -1 1 0\n",2.0)){std::puts("FAIL positive log ratio accepted");fail=1;}
  if(!throws("EMBER_LITHIUM_DIAGNOSTIC 3\n2 -0.5 nan 0 0 0 1 -1 1 0\n",2.0)){std::puts("FAIL non-finite rate accepted");fail=1;}
  if(!throws("EMBER_LITHIUM_DIAGNOSTIC 3\n2 -0.5 0 0 0 0 1 -1 1 1\n",2.0)){std::puts("FAIL complete history with nonzero origin accepted");fail=1;}
  {LithiumDiagnostic z;z.complete=false;z.origin_age=0;write_lithium_sidecar(base,4.0,z);LithiumDiagnostic zr;   // partial from age 0
   if(!read_lithium_sidecar(base,4.0,zr) || zr.complete || zr.origin_age!=0) {std::puts("FAIL partial history from age 0");fail=1;}}
  if(!throws("EMBER_LITHIUM_DIAGNOSTIC 3\n2 -0.5 0 0 0 0 1 -1 1 0\n",3.0)){std::puts("FAIL age mismatch accepted");fail=1;}
  if(!throws("EMBER_LITHIUM_DIAGNOSTIC 3\n2 -0.5 0 0 0 0 1 -1 1 0 extra\n",2.0)){std::puts("FAIL trailing data accepted");fail=1;}
  std::remove((base+".lithium").c_str());
  // 5. Scope transition: fully convective steps integrate; the first non-fully-convective
  //    state invalidates permanently, records its age and freezes the ratio.
  LithiumDiagnostic g;g.rate=1e-15;
  advance_lithium_state(g,true,2e-15,10.0,1e14);
  const double before=g.log_ratio;
  if(!(before<0) || !g.valid) {std::puts("FAIL fully convective step did not deplete");fail=1;}
  advance_lithium_state(g,false,5e-15,20.0,1e14);
  if(g.valid || g.invalid_age!=20.0 || g.log_ratio!=before) {std::puts("FAIL invalidation transition");fail=1;}
  advance_lithium_state(g,true,9e-15,30.0,1e14);
  if(g.valid || g.log_ratio!=before) {std::puts("FAIL invalid history resumed");fail=1;}
  // exact log-mean integral for an exponentially changing rate
  LithiumDiagnostic h;h.rate=1.0;advance_lithium_state(h,true,std::exp(2.0),1.0,1.0);
  if(std::abs(-h.log_ratio-(std::exp(2.0)-1)/2.0)>1e-12) {std::puts("FAIL log-mean integral");fail=1;}
  std::printf("sidecar and scope checks %s\n",fail?"see failures":"pass");
  return fail;
}

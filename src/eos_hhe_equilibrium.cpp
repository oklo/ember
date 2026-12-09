#include "ember/eos_hhe_equilibrium.hpp"
#include "ember/hhe_phase.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/detail/hhe_mixing.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include <algorithm>
#include <atomic>
#include <mutex>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace ember {
namespace {
using DenseJet=detail::Taylor3<5>;
inline constexpr std::array<std::array<unsigned,3>,10> dense_powers{{
  {0,0,0},{1,0,0},{0,1,0},{0,0,1},{2,0,0},
  {1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}}};
inline DenseJet unpack(const std::array<HelmholtzJet,10>&values){
  constexpr unsigned factorial[]={1,1,2,6};DenseJet result;
  for(unsigned k=0;k<10;++k){const auto p=dense_powers[k];
    for(unsigned a=0;a+p[0]+p[1]+p[2]<=3;++a)
      for(unsigned b=0;a+b+p[0]+p[1]+p[2]<=3;++b){
        const unsigned code=a+(b<<2)+(p[0]<<4)+(p[1]<<6)+(p[2]<<8);
        result.c[DenseJet::layout.lookup[code]]=values[k][a][b]/
          (factorial[a]*factorial[b]*factorial[p[0]]*factorial[p[1]]*factorial[p[2]]);
      }
  }
  return result;
}
inline DenseJet smooth(const DenseJet&value,double lo,double hi){
  if(value.value()<=lo)return DenseJet(0);
  if(value.value()>=hi)return DenseJet(1);
  const auto x=(value-lo)/(hi-lo);return x*x*x*(10+x*(-15+6*x));
}
inline DenseJet mix_potential(const Composition&c,double scale=constants::R_gas){
  const auto x=DenseJet::variable(c.X[0],2),y=DenseJet::variable(c.X[1],3),z=DenseJet::variable(c.Z(),4);
  const auto xl=[](const DenseJet& n) {
    const double v=n.value();if(!(v>0))return DenseJet(0);
    if(v>=1e-100)return n*log(n);
    // n is affine in composition. Only its value, gradient and Hessian
    // enter the phase interface or exported material channels. Form these
    // directly: log(n)'' overflows below ~1e-154 although (n log n)''=1/n
    // is still representable. Pure third composition derivatives are not
    // supplied by this material interface (has_third remains false).
    const double l=std::log(v);
    if(v>=1e-300) {const auto d=n-v;return v*l+(l+1)*d+(.5/v)*d*d;}
    DenseJet result(v*l);
    for(unsigned i=0;i<5;++i) {
      const unsigned ci=1u<<(2*i);const double ai=n.c[DenseJet::layout.lookup[ci]];
      result.c[DenseJet::layout.lookup[ci]]=(l+1)*ai;
      for(unsigned j=i;j<5;++j) {
        const unsigned cj=1u<<(2*j);const double aj=n.c[DenseJet::layout.lookup[cj]];
        // Form a_i a_j / n without the potentially infinite intermediate 1/n.
        result.c[DenseJet::layout.lookup[ci+cj]]=(ai/std::sqrt(v))*(aj/std::sqrt(v))/(i==j?2.:1.);
      }
    }
    return result;
  };
  auto result=scale*(xl(x)+xl(y/3)+xl((1-x-y-z)/4)
    -.5*y*std::log(nuclides[1].A/nuclides[2].A));
  for(const auto&m:gs98_metals)if(m.charge!=19)result=result+scale*xl(z*m.fraction/m.mass_number);
  return result;
}
} // namespace

struct HHeEquilibriumEos::Implementation {
 const MaterialEos& old_;const MaterialEos& liquid_;
 ColdHeliumOptions options_;
 HHePhaseOptions phase_options()const {
  HHePhaseOptions o;o.hydrogen_freezing=options_.hydrogen_freezing;o.ultratrace_hydrogen=options_.ultratrace_hydrogen;o.maximum_liquid_gamma=options_.phase_liquid_gamma;
  o.bc22_proton_extension=options_.bc22_proton_extension;
  o.proton_exchange_extension=options_.proton_exchange_extension;
  o.cold_trace_hydrogen=options_.cold_trace_hydrogen;
  o.dilute_hydrogen_band=options_.dilute_hydrogen_band;
  o.mixed_hydrogen_extension=options_.hhe_mixed_solid_extension;
  o.proton_polarization=options_.hhe_proton_polarization;
  o.trace_quantum_extension=options_.trace_quantum_extension;
  o.crystal_quantum_extension=options_.crystal_quantum_extension;return o;
 }
 std::shared_ptr<const char> identity_{std::make_shared<const char>(0)};
 struct Answer {std::array<HelmholtzJet,10> jets;std::array<double,6> solid;double margin{0};bool single{false};};
 DenseJet weight(double T,double rho,const Composition&c)const {
  const double full=options_.hhe_liquid_composition_extension?.80:.15,none=options_.hhe_liquid_composition_extension?.85:.20;
  if(c.Z()>1e-8||c.X[0]<=0||c.X[0]>=none||rho<=1000||rho>=10000)return DenseJet(0);
  const auto x=DenseJet::variable(c.X[0],2),y=DenseJet::variable(c.X[1],3),z=DenseJet::variable(c.Z(),4);
  const auto lt=DenseJet::variable(std::log(T),0),lr=DenseJet::variable(std::log(rho),1);
  const auto ye=x+2*y/3+(1-x-y-z)/2+gs98_ion_moment(1)*z;
  const auto gamma=detail::ioffe::plasma(lt,lr+log(ye/constants::amu),4.,2.).gami;
  // Keep the upper overlap broad enough that its density derivative does not
  // reverse thermal expansion when the two phase treatments freeze at
  // slightly different temperatures. Phase and quantum limits still apply.
  // An explicitly selected trace approximation: retain the original solid
  // solution deep inside almost pure He. All pressure, energy and chemical
  // responses include the derivatives of this common potential weight.
  // This is not a claim of equilibrium against an unsupported enriched liquid.
  const auto trace_solid=options_.hhe_trace_solid?
      smooth(gamma,300.,350.)*(1-smooth(x+y+z,
        hydrogen_freezing_enabled(options_.hydrogen_freezing)?2e-5:2e-6,
        hydrogen_freezing_enabled(options_.hydrogen_freezing)?5e-5:5e-6)):DenseJet(0);
  return (1-trace_solid)*(1-smooth(x,full,none))
    *smooth(lr,std::log(1000.),std::log(1100.))*(1-smooth(lr,std::log(5000.),std::log(10000.)))
    *smooth(gamma,120.,125.);
 }
 PhasePotential phase(const PhaseCoordinates&q,HHePhase which,const Composition&reference)const {
  const auto c=composition(q,reference);const double T=std::exp(q[0]),rho=std::exp(q[1]);
  const auto liquid=unpack(liquid_.material_jets(T,rho,c,10));
  // Avoid overflowing R times the ideal-metal curvature before dividing
  // it back out. Retain ordinary arithmetic away from this extreme tail.
  auto f=c.Z()>0&&c.Z()<1e-290?
      liquid/constants::R_gas+mix_potential(c,1.):
      (liquid+mix_potential(c))/constants::R_gas;
  // The table interface supplies at most two composition derivatives.
  // Equilibrium thermal third derivatives therefore use nearby solved states.
  PhasePotential p;p.value=f.value();p.has_third=false;
  for(unsigned i=0;i<5;++i){DenseJet::Powers a{};++a[i];p.gradient[i]=f.derivative(a);
   for(unsigned j=0;j<5;++j){auto b=a;++b[j];p.hessian[i][j]=f.derivative(b);}}
  if(which==HHePhase::solid) {
   const auto delta=hhe_phase_difference(q,phase_options());
   p.value+=delta.value;
   for(unsigned i=0;i<5;++i){p.gradient[i]+=delta.gradient[i];
    for(unsigned j=0;j<5;++j)p.hessian[i][j]+=delta.hessian[i][j];}

  }
  return p;
 }
 static Composition composition(const PhaseCoordinates&q,const Composition&reference) {
  Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[0]=q[2];c.X[1]=q[3];c.X[2]=1-q[2]-q[3]-q[4];
  // Phase separation changes total Z, not the fixed elemental mixture used
  // by the material tables. A trial can enrich metals far above bulk Z.
  const double metal=reference.Z();
  if(!(metal>0))throw std::domain_error("H/He equilibrium: positive metal fraction required");
  for(std::size_t k=METAL_BEGIN;k<METAL_END;++k)c.X[k]=q[4]*(reference.X[k]/metal);
  return c;
 }
 static std::array<HelmholtzJet,10> pack(const DenseJet& f) {
  return detail::hhe_mixing::jets(f);
 }
 struct Warm{std::weak_ptr<const char> owner{};unsigned other{};PhaseCoordinates q{};PhaseState candidate{};double log_metal_fraction{};};
 struct WarmStore{std::array<Warm,128> entries{};unsigned next=0;};
 static WarmStore& warm(){thread_local WarmStore s;return s;}
 struct WarmStats {std::atomic<long> hits{0},fallbacks{0},misses{0},verified{0},different_minima{0},sign_changes{0},full_failed{0};
  std::atomic<double> worst_excess{0},worst_log_composition{0};
  void update(double de,double dx){double c=worst_excess.load();while(de>c&&!worst_excess.compare_exchange_weak(c,de)){}
   c=worst_log_composition.load();while(dx>c&&!worst_log_composition.compare_exchange_weak(c,dx)){}}
  ~WarmStats(){if(std::getenv("EMBER_PHASE_WARM_STATS"))std::fprintf(stderr,
   "phase warm start: hits %ld fallbacks %ld misses %ld | verified %ld different-minima %ld sign-changes %ld full-search-failed %ld worst |d excess| %.3e worst |d ln x| %.3e\n",
   hits.load(),fallbacks.load(),misses.load(),verified.load(),different_minima.load(),sign_changes.load(),full_failed.load(),worst_excess.load(),worst_log_composition.load());}};
 static WarmStats& warm_stats(){static WarmStats s;return s;}
 // Counters cost nothing unless EMBER_PHASE_WARM_STATS or EMBER_PHASE_WARM_VERIFY is set.
 static bool warm_counting(){static const bool on=std::getenv("EMBER_PHASE_WARM_STATS")||std::getenv("EMBER_PHASE_WARM_VERIFY");return on;}
 Answer calculate(double T,double rho,const Composition&c,const DenseJet&w)const {
  const PhaseCoordinates q{std::log(T),std::log(rho),c.X[0],c.X[1],c.Z()};
  const std::array<PhaseEvaluator,2> phases{
   [&](const auto&v){return phase(v,HHePhase::liquid,c);},
   [&](const auto&v){return phase(v,HHePhase::solid,c);}};
  double trace_metal_coefficient=0;
  for(const auto& metal:gs98_metals)if(metal.charge!=19)
    trace_metal_coefficient+=metal.fraction/metal.mass_number;
  const auto host=phases[0](q);
  const auto search=[&](const auto&bulk,unsigned other,std::initializer_list<double> guesses) {
   std::optional<PhaseTangent> best;std::string error;
   for(double factor:guesses)try {
    auto t=phase_tangent(q,bulk,{q[1],{std::min(ocp_proton_reference(options_.hhe_proton_polarization)?.95:.19,q[2]*factor),q[3],q[4]},0},phases[other],trace_metal_coefficient);
    if(!best||t.excess<best->excess)best=t;
   }catch(const std::exception&e){error=e.what();}
   if(!best)throw std::domain_error("H/He phase selection: "+error);return *best;
  };
  const auto trace_search=[&](const auto&bulk) {
   if(!(hydrogen_freezing_enabled(options_.hydrogen_freezing) && q[4]<(options_.hhe_trace_margin!=.1?1e-12:1e-16)))
    throw std::domain_error("H/He trace comparison: finite metal inventory or approximation not selected");
   std::optional<PhaseTangent> lowest;
   for(double z:{q[4],1e-8,1e-6}) {
    std::optional<PhaseTangent> best;std::string error;
    for(double factor:{1.,3.,10.})try {
     const PhaseState seed{q[1],{std::min(ocp_proton_reference(options_.hhe_proton_polarization)?.95:.19,q[2]*factor),q[3],z},0};
     auto t=phase_tangent_fixed_metals(q,bulk,seed,phases[0],z,trace_metal_coefficient);
     if(!best||t.excess<best->excess)best=t;
    }catch(const std::exception&e){error=e.what();}
    if(!best)throw std::domain_error("H/He trace comparison: "+error);
    if(best->excess<0 && best->excess>=options_.hhe_trace_margin) {
      // Metastable trace-H solid closure: keep the dissolved single solid; recorded on stderr.
      static std::atomic<long> count{0};
      if(count.fetch_add(1)%100000==0)std::fprintf(stderr,"metastable H/He trace solid: T=%.5g rho=%.5g X=%.5g excess=%.4g\n",T,rho,c.X[0],best->excess);
      best->excess=1e-3;
    }
    if(!(best->excess>=options_.hhe_trace_margin))
      {std::ostringstream m;m<<std::setprecision(5)<<"H/He trace comparison: insufficient free-energy margin T="<<T<<" rho="<<rho<<" X="<<c.X[0]<<" Y3="<<c.X[1]<<" Z="<<c.Z()<<" excess="<<best->excess;throw std::domain_error(m.str());}
    if(!lowest||best->excess<lowest->excess)lowest=best;
   }
   return *lowest;
  };
  // Optional solver-only warm start (phase_warm_start): seed one tangent solve from the nearest earlier converged
  // competitor (same competing phase, nearby bulk state), with its composition rescaled by the bulk ratio. The phase
  // equations, acceptance and domain checks are unchanged; any failure falls back to the full multi-seed search.
  // Not a global-minimum guarantee: EMBER_PHASE_WARM_VERIFY reruns the full search and records discrepancies.
  const auto find=[&](const auto&bulk,unsigned other,std::initializer_list<double> guesses) {
   if(!options_.phase_warm_start)return search(bulk,other,guesses);
   // Absent (non-positive) composition coordinates: no warm start (the search itself decides admissibility).
   const bool positive=q[2]>0&&q[3]>0&&q[4]>0;
   auto& w=warm();const Warm* near=nullptr;double d=INFINITY;
   if(positive)for(const auto& e:w.entries) {
    // Owned identity: an entry from a destroyed provider never matches, even if its address is reused.
    if(e.other!=other||e.owner.expired()||e.owner.lock()!=identity_)continue;
    if(!(e.q[2]>0&&e.q[3]>0&&e.q[4]>0))continue;
    double m=std::max(std::abs(e.q[0]-q[0]),std::abs(e.q[1]-q[1]));
    for(unsigned k=2;k<5;++k)m=std::max(m,std::abs(std::log(q[k]/e.q[k]))/5);
    if(m<=.02&&m<d){d=m;near=&e;}
   }
   const auto store=[&](const PhaseTangent& t){if(positive)w.entries[w.next++%w.entries.size()]={identity_,other,q,t.candidate,t.log_metal_fraction};};
   if(near) {
    PhaseState seed=near->candidate;seed.log_density+=q[1]-near->q[1];
    for(unsigned k=0;k<3;++k)seed.composition[k]*=q[k+2]/near->q[k+2];
    const double log_metal=near->log_metal_fraction+std::log(q[4]/near->q[4]);
    std::optional<PhaseTangent> t;
    try{if(seed.composition[0]+seed.composition[1]+seed.composition[2]<1)t=phase_tangent(q,bulk,seed,phases[other],trace_metal_coefficient,log_metal);}catch(const std::exception&){}
    if(t) {
     if(warm_counting())++warm_stats().hits;
     static const bool verify=std::getenv("EMBER_PHASE_WARM_VERIFY")!=nullptr;
     if(verify) {
      try{const auto full=search(bulk,other,guesses);++warm_stats().verified;
       const double de=std::abs(full.excess-t->excess);double dx=0;
       for(unsigned k=0;k<2;++k)dx=std::max(dx,std::abs(std::log(full.candidate.composition[k]/t->candidate.composition[k])));
       dx=std::max(dx,std::abs(full.log_metal_fraction-t->log_metal_fraction));
       if((full.excess<0)!=(t->excess<0))++warm_stats().sign_changes;
       if(de>1e-6*std::max(1.,std::abs(full.excess))||dx>1e-4)++warm_stats().different_minima;
       warm_stats().update(de,dx);
      }catch(const std::exception&){++warm_stats().full_failed;}
     }
     store(*t);return *t;
    }
    if(warm_counting())++warm_stats().fallbacks;
   } else if(warm_counting())++warm_stats().misses;
   auto t=search(bulk,other,guesses);store(t);return t;
  };
  const auto require_band_margin=[&](const PhaseTangent& t) {
   if(!options_.dilute_hydrogen_band||std::abs(t.excess)>=.1)return;
   const auto& k=t.candidate.composition;
   if(k[0]>options_.trace_hydrogen)return;
   const double ye=k[0]+2*k[1]/3+(1-k[0]-k[1]-k[2])/2+gs98_ion_moment(1)*k[2];
   const auto h=detail::ioffe::plasma(q[0],t.candidate.log_density+std::log(ye/constants::amu),1.,1.);
   double old_bound=k[0]<=options_.ultratrace_hydrogen?
       trace_hydrogen_quantum_bound(options_.maximum_ultratrace_hydrogen_quantum,k[0],k[2],
           options_.trace_quantum_extension,options_.cold_trace_hydrogen,hhe_comparison_maximum_metals):
       options_.maximum_trace_hydrogen_quantum;
   const double lambda=constants::h/std::sqrt(2*std::acos(-1.)*constants::amu*constants::kB*T);
   const double exchange=.5*std::exp(t.candidate.log_density)*k[0]/constants::amu*lambda*lambda*lambda;
   if(options_.bc22_proton_extension&&proton_liquid_domain(h.rsi,h.gami,exchange,true,options_.proton_exchange_extension))
     old_bound=std::max(old_bound,proton_liquid_quantum_ceiling(options_.proton_exchange_extension));
   if(h.tpt>old_bound)
     throw std::domain_error("H/He phase selection: newly admitted dilute-H competitor within the 0.1 free-energy margin");
  };
  // Optional conditional liquid continuation. The supported solid composition
  // grid includes every assessed composition interval through Xs=.2, or
  // .3 with the mixed-solid extension. It is not a global phase diagram.
  const auto boundary_comparison=[&]() {
   const double pressure=q[1]+std::log(host.gradient[1]),gh=host.value+host.gradient[1];
   PhaseTangent best;best.excess=INFINITY;unsigned covered=0;
   for(double xs:{1e-7,1e-5,1e-4,1e-3,.01,.03,.06,.1,.14,.18,.2,.225,.25,.275,.3,.35,.4,.5,.6,.7,.8}) {
    if(xs>.2&&!options_.hhe_mixed_solid_extension)continue;
    if(xs>.3&&!ocp_proton_reference(options_.hhe_proton_polarization))continue;
    for(double f:{.001,.01,.1,.3,1.,2.,4.}) {
     PhaseCoordinates t{q[0],q[1],xs,std::min(q[3]*f,.9*(1-xs-q[4])),q[4]};
     auto p=phases[1](t);
     for(unsigned it=0;it<30;++it) {
      const double r=t[1]+std::log(p.gradient[1])-pressure;
      const double step=r/(1+p.hessian[1][1]/p.gradient[1]);
      t[1]-=step;p=phases[1](t);if(std::abs(step)<1e-11)break;
     }
     if(!(std::abs(t[1]+std::log(p.gradient[1])-pressure)<1e-9))
      throw std::domain_error("H/He liquid comparison: pressure equality unresolved");
     double excess=p.value+p.gradient[1]-gh;
     for(unsigned k=2;k<5;++k)excess-=host.gradient[k]*(t[k]-q[k]);
     if(!std::isfinite(excess))throw std::domain_error("H/He liquid comparison: invalid excess");
     ++covered;if(excess<best.excess) {best.excess=excess;best.candidate={t[1],{t[2],t[3],t[4]},0};}
    }
   }
   const unsigned expected=ocp_proton_reference(options_.hhe_proton_polarization)?147u:options_.hhe_mixed_solid_extension?105u:77u;
   if(covered!=expected || (!ocp_proton_reference(options_.hhe_proton_polarization) && !(best.excess>=.005))) {
    std::ostringstream message;message<<"H/He liquid comparison: supported solid within margin, excess="<<best.excess;
    throw std::domain_error(message.str());
   }
   return best;
  };
  // Cold interface soft-min (negative hhe_trace_margin only): below 35000 K, with metals below 1e-8
  // and X<0.985, the H/He interface is one soft-min of its liquid and its H-dissolving solid
  // (width 0.01 kT/ion) instead of a tangent search and two-phase split. Those flip between
  // solvers at roundoff-size Z and make F discontinuous in the few interface cells. No H-rich
  // liquid is split off; see REPORT for the energy bound. Only cells already colder than the
  // limit use it, so each cell switches once.
  if(options_.hhe_trace_margin<0 && T<35000 && c.Z()<1e-8 && c.X[0]<.985) {
    Answer closed;const auto L=unpack(liquid_.material_jets(T,rho,c,10));
    DenseJet df;bool solid_available=true;
    try {
      const auto delta=hhe_phase_difference(q,phase_options());
      constexpr unsigned factorial[]{1,1,2,6};
      for(unsigned k=0;k<DenseJet::count;++k){
        const auto powers=DenseJet::layout.powers[k];std::array<unsigned,3> index{};unsigned n=0,denom=1;
        for(unsigned j=0;j<5;++j){denom*=factorial[powers[j]];for(unsigned z=0;z<powers[j];++z)index[n++]=j;}
        const double v=n==0?delta.value:n==1?delta.gradient[index[0]]:n==2?delta.hessian[index[0]][index[1]]:delta.third[index[0]][index[1]][index[2]];
        df.c[k]=constants::R_gas*v/denom;
      }
    }catch(const std::domain_error& e){solid_available=false;
      static std::atomic<long> count{0};
      if(count.fetch_add(1)<4)std::fprintf(stderr,"interface solid unavailable T=%.5g rho=%.5g X=%.5g: %s\n",T,rho,c.X[0],e.what());
    }
    closed.solid={};closed.single=false;closed.margin=0;
    if(!solid_available)closed.jets=pack(L);
    else {
      const double moles=c.X[0]+c.X[1]/3+c.X[2]/4;
      const double W=.01*constants::R_gas*moles;
      const double d=df.value()/W;
      using detail::log;using detail::exp;
      if(d>36)closed.jets=pack(L);
      else if(d<-36){closed.jets=pack(L+df);closed.solid[0]=1;}
      else {
        const DenseJet D=df/W;
        closed.jets=pack(L-W*log(1+exp(-D)));
        const DenseJet share=1/(1+exp(D));
        closed.solid[0]=share.value();
        for(unsigned k=0;k<5;++k){DenseJet::Powers p{};++p[k];closed.solid[k+1]=share.derivative(p);}
      }
    }
    if(w.value()!=1) {
      const auto base=old_.material_jets(T,rho,c,10);
      closed.jets=pack(unpack(base)+w*(unpack(closed.jets)-unpack(base)));
      const auto old=cold_helium_solid_response(T,rho,c,options_);const double difference=closed.solid[0]-old[0];
      for(unsigned k=0;k<5;++k){DenseJet::Powers p{};++p[k];closed.solid[k+1]=old[k+1]+w.value()*(closed.solid[k+1]-old[k+1])+w.derivative(p)*difference;}
      closed.solid[0]=old[0]+w.value()*difference;
    }
    return closed;
  }
  // Cold H/He interface closure (negative hhe_trace_margin only): at noise-level metals, X<=0.15 and
  // far below He melting, keep H dissolved in one He solid. The two-phase tangent there flips with
  // roundoff-size Z, so the choice between solvers makes F discontinuous; the excess is ~0.01 kT.
  const double interface_coupling=[&]{
    const double ye=c.X[0]+2*c.X[1]/3+c.X[2]/2+gs98_ion_moment(1)*c.Z();
    const auto pl=detail::ioffe::plasma(q[0],q[1]+std::log(ye/constants::amu),4.,2.);return pl.gami;}();
  const bool cold_interface=options_.hhe_trace_margin<0 && q[4]<1e-12 && c.X[0]<=.15 && interface_coupling>230;
  const auto competitor=[&]() {
   if(!options_.hhe_liquid_composition_extension)return find(host,1,{.1,.3,1.});
   const double solid_limit=ocp_proton_reference(options_.hhe_proton_polarization)?.8:options_.hhe_mixed_solid_extension?.3:.2;
   if(c.X[0]>solid_limit) {
    auto candidate=boundary_comparison();bool stationary_found=false;std::string why;
    try {const auto stationary=find(host,1,{.1,.3,1.});stationary_found=true;if(stationary.excess<candidate.excess)candidate=stationary;}
    catch(const std::domain_error& e) {why=e.what();}
    if(ocp_proton_reference(options_.hhe_proton_polarization) && candidate.excess>=0 && candidate.excess<.005 && !stationary_found)
      throw std::domain_error("H/He liquid comparison: near-zero nonstationary competitor; "+why);
    if(!ocp_proton_reference(options_.hhe_proton_polarization) && candidate.excess<.005)
      throw std::domain_error("H/He liquid comparison: lower stationary solid");
    return candidate;
   }
   try{return find(host,1,{.1,.3,1.});}
   catch(const std::domain_error&) {
    if(c.X[0]>.15)return boundary_comparison();
    if(cold_interface){PhaseTangent solid_wins;solid_wins.excess=-1;return solid_wins;}
    throw;
   }
  }();if(!cold_interface)require_band_margin(competitor);Answer answer;
  if(competitor.excess>=0) {
   answer.jets=liquid_.material_jets(T,rho,c,10);answer.solid={};answer.single=true;answer.margin=competitor.excess;
  }else {
   std::optional<PhaseTangent> lc;
   if(q[2]<=.8 || !ocp_proton_reference(options_.hhe_proton_polarization)) {
    const auto sh=phases[1](q);
    if(cold_interface){lc=PhaseTangent{};lc->excess=1e-3;}
    else try {lc=find(sh,0,{1.,3.,10.});}
    catch(const std::domain_error&) {
     if(!hydrogen_freezing_enabled(options_.hydrogen_freezing) || q[4]>=(options_.hhe_trace_margin!=.1?1e-12:1e-16))throw;
     lc=trace_search(sh);
    }
    if(!cold_interface)require_band_margin(*lc);
   }
   if(lc && lc->excess>=0) {
    answer.single=true;answer.margin=std::min(-competitor.excess,lc->excess);
    answer.jets=liquid_.material_jets(T,rho,c,10);
    const auto delta=hhe_phase_difference(q,phase_options());
    DenseJet df;constexpr unsigned factorial[]{1,1,2,6};
    for(unsigned k=0;k<DenseJet::count;++k){
      const auto powers=DenseJet::layout.powers[k];std::array<unsigned,3> index{};unsigned n=0,denom=1;
      for(unsigned j=0;j<5;++j){denom*=factorial[powers[j]];for(unsigned z=0;z<powers[j];++z)index[n++]=j;}
      const double v=n==0?delta.value:n==1?delta.gradient[index[0]]:n==2?delta.hessian[index[0]][index[1]]:delta.third[index[0]][index[1]][index[2]];
      df.c[k]=constants::R_gas*v/denom;
    }
    answer.jets=pack(unpack(answer.jets)+df);
    answer.solid={1,0,0,0,0,0};
   } else {
    std::optional<PhaseMixtureMaterial> equilibrium;std::string error;
    // Endpoint tangent excesses estimate the slope of the mixing free energy.
    // A secant estimate starts near the minimum even when the solid fraction
    // is tiny. This changes only the Newton seed, not phase acceptance.
    const double estimate=lc?std::clamp(competitor.excess/(competitor.excess+lc->excess),1e-8,1-1e-8):.1;
    // Larger solid-fraction guesses converge sooner in the freezing layer;
    // retain the smaller guesses as fallbacks with the same acceptance test.
    for(double f:{estimate,.4,.8,.95,.99,.1,.01})try {
     auto b=competitor.candidate;b.mass_fraction=f;PhaseState a;a.mass_fraction=1-f;
     a.log_density=std::log((1-f)/(1/rho-f*std::exp(-b.log_density)));
     for(unsigned j=0;j<3;++j){const double ratio=b.composition[j]/q[j+2];a.composition[j]=q[j+2]/(1-f+f*ratio);b.composition[j]=ratio*a.composition[j];}
     const std::array<PhaseState,2> seed{a,b};equilibrium=phase_equilibrium_material(q,seed,phases,3e-5);break;
    }catch(const std::exception&e){error=e.what();}
    if(!equilibrium){std::ostringstream message;message<<std::setprecision(5)<<"H/He phase split T="<<T<<" rho="<<rho<<" X="<<c.X[0]<<" Y3="<<c.X[1]<<" Z="<<c.Z()<<": "<<error;throw std::domain_error(message.str());}
    answer.jets=pack(unpack(equilibrium->jets)-mix_potential(c));
    answer.solid[0]=equilibrium->equilibrium.phases[1].mass_fraction;
    for(unsigned k=0;k<5;++k)answer.solid[k+1]=equilibrium->equilibrium.fraction_response[1][k];
   }
  }
  if(w.value()!=1) {
   answer.single=false;
   const auto base=old_.material_jets(T,rho,c,10);
   answer.jets=pack(unpack(base)+w*(unpack(answer.jets)-unpack(base)));
   const auto old=cold_helium_solid_response(T,rho,c,options_);const double difference=answer.solid[0]-old[0];
   for(unsigned k=0;k<5;++k){DenseJet::Powers p{};++p[k];answer.solid[k+1]=old[k+1]+w.value()*(answer.solid[k+1]-old[k+1])+w.derivative(p)*difference;}
   answer.solid[0]=old[0]+w.value()*difference;
  }
  return answer;
 }
 // Optional reuse (phase_reuse_radius > 0): for IDENTICAL composition, translate a cached single-phase answer's jets
 // (each channel as the polynomial of its supplied order) over |dlnT|,|dlnrho| <= radius. Only with full equilibrium
 // weight at both states and a phase-selection margin >= 0.05 R_gas T/g; domain checks still run at the new state.
 static Answer translate(const Answer& a,double dt,double dr) {
  Answer out=a;constexpr double f[]{1,1,2,6};
  for(std::size_t k=0;k<10;++k){const unsigned top=k==0?3:(k<4?2:1);
   for(unsigned i=0;i<=top;++i)for(unsigned j=0;i+j<=top;++j){double v=0;
    for(unsigned p=0;i+p<=top;++p)for(unsigned q=0;i+p+j+q<=top;++q)v+=a.jets[k][i+p][j+q]*std::pow(dt,p)*std::pow(dr,q)/(f[p]*f[q]);
    out.jets[k][i][j]=v;}}
  return out;
 }
 struct ReuseStats {std::atomic<long> calls{0},exact{0},reused{0},solved{0};std::atomic<double> worst{0};
  std::mutex mutex;double worst_value{0},pressure{0},heat{0},force{0};int wk{-1},wi{-1},wj{-1};
  ~ReuseStats(){if(std::getenv("EMBER_PHASE_REUSE_STATS"))std::fprintf(stderr,
    "phase reuse: calls %ld exact %ld reused %ld solved %ld worst-verified %.3e (channel %d, lnT order %d, lnrho order %d); pressure %.3e heat %.3e composition force %.3e\n",
    calls.load(),exact.load(),reused.load(),solved.load(),worst.load(),wk,wi,wj,pressure,heat,force);}};
 static ReuseStats& stats(){static ReuseStats s;return s;}
 Answer cached(double T,double rho,const Composition&c,const DenseJet&w)const {
  struct Entry{std::shared_ptr<const char> owner{};double T{},rho{};Composition c;Answer a;};
  thread_local std::array<Entry,64> entries;thread_local unsigned next=0;
  static const bool counting=std::getenv("EMBER_PHASE_REUSE_STATS")||std::getenv("EMBER_PHASE_REUSE_VERIFY");
  if(counting)++stats().calls;
  for(const auto&e:entries)if(e.owner==identity_&&e.T==T&&e.rho==rho&&e.c==c){if(counting)++stats().exact;return e.a;}
  const double r=options_.phase_reuse_radius;
  if(r>0 && w.value()==1) {
   const double lt=std::log(T),lr=std::log(rho);const Entry* best=nullptr;double d=INFINITY;
   for(const auto&e:entries)if(e.owner==identity_&&e.c==c&&e.a.single&&e.a.margin>=.05) {
    const double dt=lt-std::log(e.T),dr=lr-std::log(e.rho),m=std::max(std::abs(dt),std::abs(dr));
    if(m<=r&&m<d){d=m;best=&e;}}
   if(best) {
    liquid_.validate_composition_domain(T,rho,c);
    auto a=translate(best->a,lt-std::log(best->T),lr-std::log(best->rho));
    if(counting)++stats().reused;
    static const bool reuse_verify=std::getenv("EMBER_PHASE_REUSE_VERIFY")!=nullptr;
    if(reuse_verify) {
     const auto x=calculate(T,rho,c,w);double worst=0;int wk=-1,wi=-1,wj=-1;
     for(std::size_t k=0;k<10;++k){double scale=0;for(const auto& row:x.jets[k])for(double v:row)scale=std::max(scale,std::abs(v));
      for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<4;++j){const double e=std::abs(a.jets[k][i][j]-x.jets[k][i][j])/std::max(scale,1e-300);
       if(e>worst){worst=e;wk=int(k);wi=int(i);wj=int(j);}}}
     if(x.single!=a.single||x.solid[0]!=a.solid[0])worst=INFINITY;
     // Physical responses from the same jets: pressure (F/T density derivative), heat capacity (thermal
     // second derivatives) and composition forces (first composition channels), relative errors.
     const auto rel=[](double u,double v){return std::abs(u-v)/std::max(std::abs(v),1e-300);};
     const auto& A=a.jets;const auto& B=x.jets;
     const double ep=rel(A[0][0][1],B[0][0][1]),ec=rel(A[0][2][0]+A[0][1][0],B[0][2][0]+B[0][1][0]);
     double ef=0;for(std::size_t k=1;k<4;++k)ef=std::max(ef,rel(A[k][0][0],B[k][0][0]));
     {std::lock_guard g(stats().mutex);
      if(worst>stats().worst_value){stats().worst_value=worst;stats().wk=wk;stats().wi=wi;stats().wj=wj;}
      stats().pressure=std::max(stats().pressure,ep);stats().heat=std::max(stats().heat,ec);stats().force=std::max(stats().force,ef);}
     double cur=stats().worst.load();while(worst>cur&&!stats().worst.compare_exchange_weak(cur,worst)){}
    }
    return a;
   }
  }
  if(counting)++stats().solved;
  auto a=calculate(T,rho,c,w);entries[next++%entries.size()]={identity_,T,rho,c,a};return a;
 }
 public:
 Implementation(const MaterialEos&old,const MaterialEos&liquid,const ColdHeliumOptions&o):old_(old),liquid_(liquid),options_(o){
  validate_proton_polarization(o.hhe_proton_polarization,o.hydrogen_freezing);
  if(!o.mixture_phase || !o.nonlinear_hhe_mixing || !o.reduced_hydrogen_anharmonic
      || o.liquid_continuation_gamma!=200.)
    throw std::invalid_argument("H/He equilibrium requires PC13, reduced hydrogen crystal and liquid continuation at Gamma=200");
  if(o.hhe_mixed_solid_extension && !o.hhe_liquid_composition_extension)
    throw std::invalid_argument("H/He mixed-solid extension requires conditional liquid coverage");
  if(ocp_proton_reference(o.hhe_proton_polarization) && !o.hhe_mixed_solid_extension)
    throw std::invalid_argument("H/He common proton polarization requires mixed-solid coverage");
  if(o.hhe_trace_solid && !o.deep_solid)
    throw std::invalid_argument("H/He trace-solid approximation requires the deep solid reference");
 }
 std::array<HelmholtzJet,10> material_jets(double T,double rho,const Composition&c,std::size_t n)const {
  const auto w=weight(T,rho,c);if(w.value()==0)return old_.material_jets(T,rho,c,n);
  return cached(T,rho,c,w).jets;
 }
 std::array<double,6> solid_response(double T,double rho,const Composition&c)const {
  const auto w=weight(T,rho,c);if(w.value()==0)return cold_helium_solid_response(T,rho,c,options_);
  return cached(T,rho,c,w).solid;
 }
 void validate_composition_domain(double T,double rho,const Composition&c)const {
  const auto w=weight(T,rho,c);if(w.value()<1)old_.validate_composition_domain(T,rho,c);
  if(w.value()>0)liquid_.validate_composition_domain(T,rho,c);
 }
 std::optional<DensityRange> density_range(double T,const Composition&c)const{return old_.density_range(T,c);}
 std::optional<DensityRange> density_range_near(double T,const Composition&c,double rho)const {
  // At full equilibrium weight the liquid reference supplies the source
  // tables for both phases. The unused original phase treatment can reject
  // a remote density anchor even when the requested state is supported.
  // Every inversion iterate still passes this EOS's material/phase checks.
  if(weight(T,rho,c).value()==1)return liquid_.density_range_near(T,c,rho);
  return old_.density_range_near(T,c,rho);
 }
};

HHeEquilibriumEos::HHeEquilibriumEos(const MaterialEos& original,const MaterialEos& liquid,
    const ColdHeliumOptions& options):impl_(std::make_unique<Implementation>(original,liquid,options)) {}
HHeEquilibriumEos::~HHeEquilibriumEos()=default;
std::array<HelmholtzJet,10> HHeEquilibriumEos::material_jets(double T,double rho,
    const Composition& c,std::size_t channels) const {
  if(channels!=1 && channels!=4 && channels!=10)
    throw std::invalid_argument("H/He equilibrium: invalid derivative channel count");
  return impl_->material_jets(T,rho,c,channels);
}
std::array<double,6> HHeEquilibriumEos::solid_response(double T,double rho,const Composition& c) const {
  return impl_->solid_response(T,rho,c);
}
void HHeEquilibriumEos::validate_composition_domain(double T,double rho,const Composition& c) const {
  impl_->validate_composition_domain(T,rho,c);
}
std::optional<Eos::DensityRange> HHeEquilibriumEos::density_range(double T,const Composition& c) const {
  return impl_->density_range(T,c);
}
std::optional<Eos::DensityRange> HHeEquilibriumEos::density_range_near(double T,const Composition& c,double rho) const {
  return impl_->density_range_near(T,c,rho);
}
} // namespace ember

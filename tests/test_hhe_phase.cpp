#include "ember/cold_helium_base.hpp"
#include "ember/hhe_phase.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* text){if(!ok){++failures;std::cerr<<text<<'\n';}}
}
int main()try {
  PhaseCoordinates q{std::log(52000.),std::log(2240.),.012,.003,1e-9};
  for(auto phase:{HHePhase::liquid,HHePhase::solid}) {
    const auto center=hhe_phase_potential(q,phase);
    check(center.has_third,"analytic third derivatives supplied");
    check(center.gradient[1]>0,"positive pressure");
    check(-center.gradient[0]-center.hessian[0][0]>0,"positive heat capacity");
    for(unsigned k=0;k<5;++k) {
      const double step=k<2?1e-4:q[k]*1e-3;
      auto a=q,b=q;a[k]+=step;b[k]-=step;
      const auto plus=hhe_phase_potential(a,phase),minus=hhe_phase_potential(b,phase);
      // Use symmetry to differentiate a non-trace coordinate whenever one
      // is available. A Z step of 1e-12 cannot resolve changes in an O(100)
      // thermal Hessian. The remaining finite-difference subtraction has an
      // explicit floating-point error estimate rather than a physical floor.
      for(unsigned i=k;i<5;++i)for(unsigned j=i;j<5;++j) {
        const double fd=(plus.hessian[i][j]-minus.hessian[i][j])/(2*step);
        const double exact=center.third[i][j][k];
        const double roundoff=32*std::numeric_limits<double>::epsilon()*
          std::max({1.,std::abs(plus.hessian[i][j]),std::abs(minus.hessian[i][j])})/step;
        const bool ok=std::abs(fd-exact)<2e-4*std::max(1.,std::abs(exact))+roundoff;
        if(!ok)std::cerr<<"phase="<<int(phase)<<" derivative="<<i<<j<<k<<" fd="<<fd<<" exact="<<exact<<" Hessian="<<center.hessian[i][j]<<'\n';
        check(ok,
            "third derivatives agree with differences of the Hessian");
      }
    }
  }
  // Broader trace-metal support remains a small thermodynamic perturbation
  // in both comparison phases; test the same potentials used by equilibrium.
  double trace_change=0;
  for(double z:{1e-6,1e-5,1e-4})for(auto phase:{HHePhase::liquid,HHePhase::solid}) {
    auto point=q;point[4]=z;
    const auto state=hhe_phase_potential(point,phase);
    auto reference=point;reference[4]=1e-9;
    const auto base=hhe_phase_potential(reference,phase);
    const double a[]{state.gradient[1],-state.gradient[0],-state.gradient[0]-state.hessian[0][0]};
    const double b[]{base.gradient[1],-base.gradient[0],-base.gradient[0]-base.hessian[0][0]};
    for(unsigned k=0;k<3;++k)trace_change=std::max(trace_change,std::abs(a[k]/b[k]-1));
    check(a[0]>0 && a[2]>0,"trace-metal phase has positive pressure and heat capacity");
  }
  check(trace_change<1e-3,"trace-metal phase perturbation remains below0.1%");
  std::cout<<"trace-metal phase P/E/Cv change "<<trace_change<<'\n';
  for(double X:{1e-7,.001,.012,.1})for(double T:{51000.,58000.}) {
    const PhaseCoordinates point{std::log(T),std::log(2400.),X,4e-7,1e-50};
    for(bool nonlinear:{false,true})for(bool entropy:{false,true})for(bool shared:{false,true}) {
      HHePhaseOptions options;options.nonlinear_mixing=nonlinear;options.solid_number_entropy=entropy;options.proton_polarization=shared?ProtonPolarization::shared_liquid:ProtonPolarization::phase_specific;
      const auto l=hhe_phase_potential(point,HHePhase::liquid,options);
      const auto s=hhe_phase_potential(point,HHePhase::solid,options);
      const auto d=hhe_phase_difference(point,options);
      if(shared) {
        auto separate=options;separate.proton_polarization=ProtonPolarization::phase_specific;
        check(l.value==hhe_phase_potential(point,HHePhase::liquid,separate).value,
              "common proton polarization leaves the liquid reference unchanged");
      }
      const std::array<double,5> scale{1,1,point[2],point[3],point[4]};
      const auto agrees=[&](double a,double b,double delta,double weight) {
        return std::abs((a-b-delta)*weight)<2e-11*std::max({1.,std::abs(a*weight),std::abs(b*weight)});
      };
      check(agrees(s.value,l.value,d.value,1),"direct phase difference matches full potentials");
      for(unsigned i=0;i<5;++i) {
        check(agrees(s.gradient[i],l.gradient[i],d.gradient[i],scale[i]),"phase difference gradient");
        for(unsigned j=0;j<5;++j) {
          check(agrees(s.hessian[i][j],l.hessian[i][j],d.hessian[i][j],scale[i]*scale[j]),"phase difference Hessian");
          for(unsigned k=0;k<5;++k)
            check(agrees(s.third[i][j][k],l.third[i][j][k],d.third[i][j][k],scale[i]*scale[j]*scale[k]),"phase difference third derivatives");
        }
      }
    }
  }
  {
    HHePhaseOptions wider;wider.mixed_hydrogen_extension=true;
    wider.bc22_proton_extension=true;wider.proton_exchange_extension=true;
    const PhaseCoordinates rich{std::log(58000.),std::log(2400.),.5,1e-4,1e-10};
    bool refused=false;
    try{hhe_phase_difference(rich,wider);}catch(const std::domain_error&){refused=true;}
    check(refused,"ordinary mixed-solid option retains its composition limit");
    wider.proton_polarization=ProtonPolarization::shared_liquid;
    const auto d=hhe_phase_difference(rich,wider);
    constexpr double step=1e-5;
    auto plus=rich,minus=rich;plus[0]+=step;minus[0]-=step;
    const auto a=hhe_phase_difference(plus,wider),b=hhe_phase_difference(minus,wider);
    check(std::isfinite(d.value)&&std::abs((a.gradient[0]-b.gradient[0])/(2*step)-d.hessian[0][0])
          <1e-5*std::max(1.,std::abs(d.hessian[0][0])),
          "common-polarization phase has consistent thermal derivatives at mixed composition");
    auto beyond=rich;beyond[2]=.81;refused=false;
    try{hhe_phase_difference(beyond,wider);}catch(const std::domain_error&){refused=true;}
    check(refused,"common-polarization phase keeps its stated composition limit");
  }
  for(double X:{1.9e-7,3e-6,1e-5}) {
    const PhaseCoordinates point{std::log(46000.),std::log(5500.),X,1e-7,1e-28};
    for(auto phase:{HHePhase::liquid,HHePhase::solid}) {
      const auto state=hhe_phase_potential(point,phase);
      check(std::isfinite(state.value+state.gradient[2]),"enriched trace H admitted in both phase potentials");
    }
  }
  {const PhaseCoordinates point{std::log(46000.),std::log(5500.),1.01e-5,1e-7,1e-28};
   bool refused=false;try{hhe_phase_potential(point,HHePhase::liquid);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"phase potential retains trace-H admission bound");}
  {// Selected wider dilute-H admission and supercooled-liquid comparison limit.
   HHePhaseOptions wide;wide.ultratrace_hydrogen=1e-4;wide.maximum_liquid_gamma=400;
   const PhaseCoordinates enriched{std::log(46000.),std::log(5500.),1.01e-5,1e-7,1e-28};
   check(std::isfinite(hhe_phase_potential(enriched,HHePhase::liquid,wide).gradient[2]),"selected ultratrace admission");
   // Cold mantle state (Gamma_He ~ 274): refused by default, then a continuous, decreasing solid-liquid difference.
   const PhaseCoordinates mantle{std::log(38000.),std::log(5986.6),1.96e-7,9.79e-8,1e-30};
   bool cold=false;try{hhe_phase_difference(mantle);}catch(const std::domain_error&){cold=true;}
   check(cold,"default liquid comparison limit Gamma_He=250");
   double previous=0;bool first=true;
   for(double T:{46000.,44000.,42000.,41000.,40000.,38000.,36000.}) {
     auto point=mantle;point[0]=std::log(T);
     const auto d=hhe_phase_difference(point,wide);
     if(T>=42000.)check(d.value==hhe_phase_difference(point).value,"limit leaves Gamma_He<=250 unchanged");
     check(d.value<0 && (first || d.value<previous),"solid stays favoured, increasingly, beyond Gamma_He=250");
     previous=d.value;first=false;
   }}
  {// Optional BC22 proton-liquid extension for ordinary H (theta_H ~ 7.6, Gamma_H ~ 70 here).
   const PhaseCoordinates layer{std::log(33000.),std::log(2000.),.05,1e-7,1e-28};
   bool refused=false;try{hhe_phase_potential(layer,HHePhase::liquid);}catch(const std::domain_error&){refused=true;}
   check(refused,"assessed proton-liquid domain refuses by default");
   HHePhaseOptions ext;ext.bc22_proton_extension=true;
   check(std::isfinite(hhe_phase_potential(layer,HHePhase::liquid,ext).gradient[2]),"selected BC22 extension admits it");
   const PhaseCoordinates cold{std::log(20000.),std::log(2000.),.05,1e-7,1e-28};
   refused=false;try{hhe_phase_potential(cold,HHePhase::liquid,ext);}catch(const std::domain_error&){refused=true;}
   check(refused,"extension keeps theta_H<=10 and Gamma_H<=120");}
  {// The conditional proton extension has the same range below the trace threshold.
   HHePhaseOptions ext;ext.bc22_proton_extension=true;
   for(double X:{1.1e-4,2.2e-4,9.9e-4,1.001e-3,.002}) {
     const PhaseCoordinates q{std::log(33000.),std::log(2303.),X,1e-8,1e-28};
     for(auto phase:{HHePhase::liquid,HHePhase::solid}) {
       bool supported=true;
       try{supported=std::isfinite(hhe_phase_potential(q,phase,ext).gradient[2]);}
       catch(const std::domain_error&){supported=false;}
       check(supported,"conditional proton range is consistent across trace threshold");
     }
     if(X<1e-3) {
       bool refused=false;try{hhe_phase_potential(q,HHePhase::liquid);}
       catch(const std::domain_error&){refused=true;}
       check(refused,"trace proton range remains opt-in");
     }
   }
  }
  {// Enriched comparison phases remain dilute; bulk selection is unchanged.
   HHePhaseOptions comparison;comparison.bc22_proton_extension=true;
   for(double Z:{1e-8,1e-7,1e-6}) {
     const PhaseCoordinates point{std::log(35000.),std::log(2158.),.04,1e-7,Z};
     for(auto phase:{HHePhase::liquid,HHePhase::solid}) {
       const auto p=hhe_phase_potential(point,phase,comparison);
       check(p.gradient[1]>0&&-p.gradient[0]-p.hessian[0][0]>0,
             "trace-enriched phase has positive pressure and heat capacity");
     }
   }
   const PhaseCoordinates beyond{std::log(35000.),std::log(2158.),.04,1e-7,1.01e-4};
   bool refused=false;try{hhe_phase_potential(beyond,HHePhase::liquid,comparison);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"comparison phases retain a finite metal limit");
  }
  // Independent full-pressure phase comparison at the cold envelope layer.
  // This point has both phases; the near-trace metal partition is solved,
  // not forced equal. Expected values come from the separate phase assessment.
  q={std::log(52376.50457315296),std::log(2240.1896472702997),
     .012045465941559442,4.133177824778784e-7,3.869781171652883e-70};
  std::array<PhaseState,2> seed{{
    {std::log(2236.),{.01384,4.112e-7,1.652e-71},.8534},
    {std::log(2265.),{.001568,4.254e-7,2.544e-69},.1466}}};
  std::array<PhaseEvaluator,2> phases{
    [](const PhaseCoordinates&x){return hhe_phase_potential(x,HHePhase::liquid);},
    [](const PhaseCoordinates&x){return hhe_phase_potential(x,HHePhase::solid);}};
  for(double temperature:{58350.,52000.}) {
    auto point=q;point[0]=std::log(temperature);
    const auto t=phase_tangent(point,phases[0](point),seed[1],phases[1]);
    check((t.excess>0)==(temperature>55000),"liquid stability changes across the calculated onset");
    check(t.residual<2e-9,"candidate pressure and chemical potentials match");
    check(t.candidate.composition[0]<point[2]/5,"incipient solid is hydrogen-depleted");
  }
  auto m=phase_equilibrium_material(q,seed,phases);
  check(m.analytic_third,"equilibrium uses analytic phase derivatives");
  check(m.equilibrium.residual<2e-8,"pressure, chemical and inventory constraints");
  const auto& a=m.equilibrium.phases[0];const auto& b=m.equilibrium.phases[1];
  check(std::abs(b.mass_fraction-.14656)<1e-4,"independent solid fraction");
  check(b.composition[0]<a.composition[0]/8,"hydrogen prefers the liquid");
  for(unsigned i=0;i<3;++i)check(std::abs((a.mass_fraction*a.composition[i]+b.mass_fraction*b.composition[i])/q[2+i]-1)<2e-8,"species inventory preserved");
  const double T=std::exp(q[0]),rho=std::exp(q[1]);
  const auto e=helmholtz_response(T,rho,m.jets[0]);
  check(std::abs(e.state.cv/2.19048767693e8-1)<2e-4,"independent equilibrium heat capacity");
  check(e.state.chiRho>0,"positive equilibrium compressibility");
  auto numeric=phases;
  for(auto& evaluator:numeric) {
    auto exact=evaluator;evaluator=[exact](const PhaseCoordinates&x){auto p=exact(x);p.has_third=false;return p;};
  }
  auto n=phase_equilibrium_material(q,m.equilibrium.phases,numeric,3e-5);
  check(!n.analytic_third,"independent finite-difference response used");
  // Compare responses to fractional abundance changes. At Z~1e-70 the
  // unweighted derivatives contain inverse trace abundances, and cancelling
  // those poles leaves meaningless relative errors in a vanishing term.
  // R_gas sets an absolute heat/entropy scale in this material F/T convention.
  const std::array<double,10> scale{1,q[2],q[3],q[4],q[2]*q[2],
    q[2]*q[3],q[2]*q[4],q[3]*q[3],q[3]*q[4],q[4]*q[4]};
  for(unsigned channel=0;channel<10;++channel) {
    const unsigned order=channel==0?0:channel<4?1:2;
    for(unsigned t=0;t+order<=3;++t)for(unsigned r=0;t+r+order<=3;++r) {
      const double u=m.jets[channel][t][r],v=n.jets[channel][t][r];
      check(std::isfinite(u)&&std::isfinite(v),"finite equilibrium material derivative");
      const double bound=3e-4*std::max({constants::R_gas,std::abs(u*scale[channel]),std::abs(v*scale[channel])});
      if(std::abs((u-v)*scale[channel])>=bound)
        std::cerr<<"material channel="<<channel<<" derivative="<<t<<r<<" analytic="<<u<<" numeric="<<v<<'\n';
      check(std::abs((u-v)*scale[channel])<bound,
            "composition and heat derivatives agree across material methods");
    }
  }
  const auto f=helmholtz_response(T,rho,n.jets[0]);
  for(auto [u,v]:{std::pair{e.dcp_dlnT,f.dcp_dlnT},
      {e.dcp_dlnRho,f.dcp_dlnRho},
      {e.dgrad_ad_dlnT,f.dgrad_ad_dlnT},
      {e.dgrad_ad_dlnRho,f.dgrad_ad_dlnRho}})
    check(std::abs(u-v)<3e-4*std::max({1.,std::abs(u),std::abs(v)}),"analytic phase response matches finite differences");
  for(auto point:{PhaseCoordinates{q[0],std::log(100.),q[2],q[3],q[4]},
                  PhaseCoordinates{q[0],q[1],q[2],q[3],.01}}) {
    bool refused=false;try{hhe_phase_potential(point,HHePhase::liquid);}
    catch(const std::domain_error&){refused=true;}
    check(refused,"unsupported branch domain refuses");
  }
  {// Optional trace-species quantum extension: admission only, continuous in abundance.
   check(trace_quantum_ramp(3e-5,3e-5,1e-4)==1 && trace_quantum_ramp(1e-4,3e-5,1e-4)==0
         && std::abs(trace_quantum_ramp(1e-4*(1-1e-9),3e-5,1e-4))<1e-12,"continuous admission ramp");
   check(trace_hydrogen_quantum_bound(12,2e-7,1e-30,true)==16 && trace_hydrogen_quantum_bound(12,2e-7,1e-30,false)==12
         && trace_hydrogen_quantum_bound(12,2e-7,2*hhe_envelope_maximum_metals,true)==12,"H bound needs the extension and trace-metal domain");
   check(helium_isotope_quantum_bound(3.,1e-14,true)==40 && helium_isotope_quantum_bound(4.,1e-14,true)==30,"He3 only");
   // Cold mantle state, theta_H ~ 12.3: refused by default, admitted with the extension.
   const PhaseCoordinates mantle{std::log(34800.),std::log(5987.),1.96e-7,9.79e-8,1e-30};
   HHePhaseOptions wide;wide.ultratrace_hydrogen=1e-4;wide.maximum_liquid_gamma=400;
   bool refused=false;try{hhe_phase_difference(mantle,wide);}catch(const std::domain_error&){refused=true;}
   check(refused,"theta_H > 12 refused without the extension");
   wide.trace_quantum_extension=true;
   check(std::isfinite(hhe_phase_difference(mantle,wide).value),"trace extension admits theta_H ~ 12.3");
   for(auto phase:{HHePhase::liquid,HHePhase::solid}) {
     const auto jet=hhe_phase_potential(mantle,phase,wide);
     check(jet.gradient[1]>0 && -jet.gradient[0]-jet.hessian[0][0]>0,
           "extended mantle has positive pressure and heat capacity");
     const double h=1e-4;auto plus=mantle,minus=mantle;plus[0]+=h;minus[0]-=h;
     const auto a=hhe_phase_potential(plus,phase,wide),b=hhe_phase_potential(minus,phase,wide);
     for(unsigned i=0;i<2;++i)
       check(std::abs((a.gradient[i]-b.gradient[i])/(2*h)-jet.hessian[i][0])
             <2e-4*std::max(1.,std::abs(jet.hessian[i][0])),
             "extended thermal and pressure derivatives match finite differences");
     auto warm=mantle;warm[0]=std::log(46000.);
     auto original=wide;original.trace_quantum_extension=false;
     const auto old=hhe_phase_potential(warm,phase,original),now=hhe_phase_potential(warm,phase,wide);
     check(old.value==now.value && old.gradient==now.gradient && old.hessian==now.hessian,
           "admission extension leaves supported free energy and derivatives unchanged");
   }}
  return failures?1:0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}

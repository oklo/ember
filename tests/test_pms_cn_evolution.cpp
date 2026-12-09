#include <any>
// Coupled 0.5-Msun regression with analytic EOS/opacity and a grey
// boundary. This tests the integration, not a physical atmosphere or track.
#include "ember/stellar_seed.hpp"
#include "ember/eos_composite.hpp"
#include "ember/metal_cn_transport.hpp"
#include "ember/deuterium_burning.hpp"
#include "ember/controller.hpp"
#include <algorithm>
#include <ctime>
#include <iomanip>
#include <iostream>

using namespace ember;
namespace {
class ControlOpacity final:public Opacity {
 public:
  OpacityState eval(double T,double rho,const Composition& c)const override {
    const double absorption=1e23*rho*std::pow(T,-3.5),base=absorption+.2*(1+c.X[0]);
    const double z=std::log(T/3e5)/.5,bump=20*std::exp(-z*z);
    return {base*(1+bump),-3.5*absorption/base-4*z*bump/(1+bump),absorption/base};
  }
  const char* name()const override{return "analytic opacity for coupled regression";}
};
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
}
int main(int argc,char**) {
  const auto start=std::clock();
  try {
    CompositeEos eos;ControlOpacity opacity;GreyAtmosphere atmosphere(eos,opacity);
    PPCNNetwork nuclear;
    auto c=solar_scaled(.7,.02);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
    c.X[1]=.001;c.X[2]-=.001;
    c.cn_molality=initial_gs98_cn(c);c=explicit_cn_material(c);
    Physics physics{&eos,&opacity,&nuclear,1.9,ConvectiveCriterion::ledoux};
    physics.explicit_metal_mixing_only=true;
    auto seed_physics=physics;
    const auto grid=argc>1?LuminosityGrid::volume_faces:LuminosityGrid::mass_nodes;
    auto initial=example::stellar_seed(256,.5*constants::Msun,.6*constants::Rsun,c,nuclear,atmosphere,3.,0.,grid);
    RelaxationOptions ro;ro.max_iterations=200;
    const auto relaxed=relax(initial,seed_physics,atmosphere,ro);
    require(relaxed.converged,"seed: "+relaxed.message);initial=relaxed.model;
    const auto controller_initial=initial;
    // Declared numerical coupling test: inject trace D into the relaxed
    // thermal control. This is not a formation model or a production restart.
    for(auto& q:initial.comp){q.X[0]-=2e-8;q[Species::H2]=2e-8;}
    EvolutionOptions options;options.relaxation=ro;options.abundance_tolerance=1e-14;
    options.max_coupling_iterations=80;
    constexpr double dt=1000*31557600.;
    const auto full=evolve_step(initial,physics,atmosphere,dt,options);
    require(full.converged,"combined step: "+full.message);
    const auto half=evolve_step(initial,physics,atmosphere,dt/2,options);
    require(half.converged,"first half: "+half.message);
    const auto end=evolve_step(half.model,physics,atmosphere,dt/2,options);
    require(end.converged,"second half: "+end.message);
    double time_error=0,first_law=0,mass_error=0,initial_D=0,final_D=0;
    const auto weights=nodal_mass_weights(initial);
    for(std::size_t i=0;i<initial.size();++i) {
      const auto& a=full.model.y[i];const auto& q=end.model.y[i];
      time_error=std::max({time_error,std::abs(a.lnr-q.lnr),std::abs(a.lnrho-q.lnrho),std::abs(a.lnT-q.lnT)});
      require(full.model.comp[i].cn_molality.has_value(),"CN inventory lost");
      require(full.model.comp[i][Species::H2]<=initial.comp[i][Species::H2]*(1+1e-12),"D increased");
      initial_D+=weights[i]/initial.M*initial.comp[i][Species::H2];
      final_D+=weights[i]/initial.M*end.model.comp[i][Species::H2];
    }
    for(const auto* s:{&full,&half,&end}) {
      first_law=std::max(first_law,std::abs(s->luminosity_balance));
      mass_error=std::max(mass_error,std::abs(s->nuclear_mass_balance));
    }
    require(time_error<1e-4,"unresolved control interval");
    require(final_D<.99*initial_D,"total D did not burn");
    require(first_law<2e-7 && mass_error<2e-5,"coupled energy accounting");
    require(full.model.age==initial.age+dt && end.model.age==initial.age+dt,"clock mismatch");
    require(full.model.luminosity_grid==grid && end.model.luminosity_grid==grid,"luminosity grid changed");
    double measured_change=0;
    for(std::size_t i=0;i<initial.size();++i) {
      for(std::size_t k=0;k<NSPEC;++k)
        measured_change=std::max(measured_change,std::abs(full.model.comp[i].X[k]-initial.comp[i].X[k]));
      for(std::size_t k=0;k<3;++k)
        measured_change=std::max(measured_change,mass_numbers[k+3]*std::abs(
            (*full.model.comp[i].cn_molality)[k]-(*initial.comp[i].cn_molality)[k]));
    }
    require(measured_change>0 && std::abs(full.abundance_change-measured_change)<1e-14,
            "reported abundance change does not match the returned stellar composition");
    if(argc>2) {
      auto predicted=initial;
      for(std::size_t i=0;i<initial.size();++i)for(std::size_t k=0;k<NVAR;++k) {
        const auto v=static_cast<Var>(k);
        predicted.y[i][v]+=2*(half.model.y[i][v]-initial.y[i][v]);
      }
      auto predicted_options=options;predicted_options.initial_structure_guess=&predicted;
      const auto predicted_step=evolve_step(initial,physics,atmosphere,dt,predicted_options);
      require(predicted_step.converged,"predicted starting structure failed: "+predicted_step.message);
      double prediction_difference=0;
      for(std::size_t i=0;i<initial.size();++i) {
        for(const auto v:{Var::lnr,Var::lnrho,Var::lnT})
          prediction_difference=std::max(prediction_difference,std::abs(predicted_step.model.y[i][v]-full.model.y[i][v]));
        for(std::size_t k=0;k<initial.comp[i].X.size();++k)
          prediction_difference=std::max(prediction_difference,std::abs(predicted_step.model.comp[i].X[k]-full.model.comp[i].X[k]));
      }
      require(prediction_difference<1e-7,"starting prediction changed the converged solution");
      require(std::abs(predicted_step.luminosity_balance)<2e-7 && std::abs(predicted_step.nuclear_mass_balance)<2e-5,
              "prediction changed energy accounting");
      predicted.m[0]*=1.01;bool mismatch_rejected=false;
      try { (void)evolve_step(initial,physics,atmosphere,dt,predicted_options); }
      catch(const std::invalid_argument&) {mismatch_rejected=true;}
      require(mismatch_rejected,"starting prediction from another mesh was accepted");
      // Fault injection tests recovery policy independently of stellar accuracy.
      // Every accepted trial still passes the normal energy checks above.
      EvolutionControlOptions control;control.step=options;
      control.predict_structure=true;
      control.target_age=controller_initial.age+dt;control.maximum_dt=dt;
      control.audit_failure_is_fatal=false;control.maximum_consecutive_rejections=3;
      EvolutionControlHooks hooks;
      std::vector<double> physics_ages,option_ages;
      hooks.physics=[&](const Model& m)->const Physics& {physics_ages.push_back(m.age);return physics;};
      hooks.configure_step=[&](const Model& m,EvolutionOptions&) {option_ages.push_back(m.age);};
      hooks.species_difference=[](const Composition& a,const Composition& b) {
        double error=0;
        for(std::size_t k=0;k<a.X.size();++k)error=std::max(error,std::abs(a.X[k]-b.X[k]));
        return error;
      };
      hooks.assess=[](const Model&,std::span<const std::array<double,3>>) {};
      hooks.cpu_seconds=[] {return 0.;};
      std::size_t calls=0;bool fail_all=false;
      hooks.audit=[&](const Model&,const EvolutionStep& step,double) {
        const bool injected=fail_all || calls==0;++calls;
        EvolutionAudit audit; audit.pass=step.converged && !injected
          && std::abs(step.luminosity_balance)<2e-7 && std::abs(step.nuclear_mass_balance)<2e-5;
        return audit;
      };
      std::vector<EvolutionAttempt> attempts;
      hooks.attempted=[&](const EvolutionAttempt& attempt) {attempts.push_back(attempt);};
      {
        // At 4 Tyr, twelve pairs of finite half-steps left nine clock
        // increments before a requested endpoint. No stellar solve belongs
        // in that roundoff remainder, but a genuinely unfinished run must
        // still be reported as unfinished.
        auto endpoint_control=control;
        endpoint_control.target_age=4098746395016.6963*31557600.;
        const double tick=endpoint_control.target_age
            -std::nextafter(endpoint_control.target_age,0.);
        auto endpoint_hooks=hooks;
        endpoint_hooks.physics=[](const Model&)->const Physics& {
          throw std::runtime_error("unexpected solve in clock remainder");
        };
        endpoint_hooks.cpu_seconds=[] {return 1.;};
        endpoint_control.maximum_cpu_seconds=1.;
        EvolutionState near{controller_initial,dt,0,0};
        near.model.age=endpoint_control.target_age-9*tick;
        const auto saved_age=near.model.age;
        const auto done=evolve(near,atmosphere,endpoint_control,endpoint_hooks);
        require(done.requested_age_reached && done.accepted_this_invocation==0
            && near.model.age==saved_age && near.model.comp==controller_initial.comp,
            "clock remainder must stop without changing the stellar model");
        near.model.age=endpoint_control.target_age-64*tick;
        const auto unfinished=evolve(near,atmosphere,endpoint_control,endpoint_hooks);
        require(!unfinished.requested_age_reached && unfinished.stop_reason=="CPU budget",
            "clock bound must not mark a larger interval complete");
      }
      EvolutionState state{controller_initial,dt,0,0};
      const auto recovered=evolve(state,atmosphere,control,hooks);
      require(recovered.requested_age_reached && state.rejected==1,
              "controller must recover from one failed audit: "+recovered.stop_reason
              +", rejected="+std::to_string(state.rejected)+", last error="
              +std::to_string(attempts.back().error_norm));
      require(attempts.size()>=2 && !attempts[0].accepted && !attempts[0].audit_pass,
              "failed full-step audit must reject the entire trial");
      require(attempts[1].start_age==controller_initial.age && attempts[1].dt==dt/2,
              "retry must start from the retained state at half the duration");
      require(physics_ages==option_ages && physics_ages.size()==2*attempts.size(),
              "each half interval must select physics and options from its own starting state");
      for(std::size_t i=0;i<attempts.size();++i)
        require(physics_ages[2*i]==attempts[i].start_age
            && physics_ages[2*i+1]==attempts[i].start_age+attempts[i].dt/2,
            "second half reused the first half's starting state");
      for(const auto& attempt:attempts)if(attempt.accepted)
        require(attempt.audit_pass && attempt.error_norm<=1,"failed trial was accepted");
      fail_all=true;attempts.clear();state={controller_initial,dt,0,0};
      const auto exhausted=evolve(state,atmosphere,control,hooks);
      require(!exhausted.requested_age_reached && state.accepted==0 && state.rejected==3,
              "persistent audit failure must stop at the rejection bound");
      require(state.model.age==controller_initial.age && state.model.comp==controller_initial.comp
          && state.metal_heat_rates.empty(),"failed trials changed the retained state");
      for(std::size_t i=0;i<controller_initial.size();++i)for(std::size_t k=0;k<NVAR;++k)
        require(state.model.y[i][static_cast<Var>(k)]==controller_initial.y[i][static_cast<Var>(k)],
                "failed trials changed retained structure");
      control.audit_failure_is_fatal=true;state={controller_initial,dt,0,0};
      const auto fatal=evolve(state,atmosphere,control,hooks);
      require(!fatal.requested_age_reached && state.rejected==1 && state.accepted==0,
              "explicit fatal-audit policy must still stop immediately");
      {
        // Optional between-solve stage (after_solve): a refusal is an ordinary rejected trial, rejected trials never
        // advance the caller record, each path stages its own copy, and h2 starts from h1's staged state and record.
        auto staged_hooks=hooks;auto staged_control=control;staged_control.predict_structure=false;
        std::vector<std::pair<double,int>> stage_calls;   // (start age, carry_in)
        staged_hooks.after_solve=[&](const Model& start,const std::any& in,EvolutionStep& step,double interval,std::any& out)->std::string {
          const int carried=std::any_cast<int>(in);stage_calls.emplace_back(start.age,carried);
          if(interval>.6*dt) {
            step.model.y.back().L*=2;out=999;
            return "synthetic refusal";
          }
          if(start.age==controller_initial.age)
            require(start.y.back().L==controller_initial.y.back().L && carried==0,
                    "a refused stage must not alter the retry model or record");
          out=carried+1;(void)step;return "";
        };
        calls=1;fail_all=false;attempts.clear();
        EvolutionState staged{controller_initial,dt,0,0};staged.carry=0;
        const auto outcome=evolve(staged,atmosphere,staged_control,staged_hooks);
        require(outcome.requested_age_reached,"in-step stage run did not finish: "+outcome.stop_reason);
        require(!attempts.empty() && !attempts[0].accepted && !attempts[0].converged
            && attempts[0].message=="synthetic refusal","a stage refusal must reject the trial with its reason");
        require(attempts.size()>1 && attempts[1].start_age==controller_initial.age && attempts[1].dt==dt/2,
            "after a stage refusal the retry must start from the retained state at half the duration");
        std::size_t accepted=0;for(const auto& attempt:attempts)accepted+=attempt.accepted;
        require(std::any_cast<int>(staged.carry)==int(2*accepted),
            "only accepted second halves may replace the caller record");
        bool h2_follows_h1=false;
        for(std::size_t i=0;i+1<stage_calls.size();++i)
          if(stage_calls[i+1].first>stage_calls[i].first && stage_calls[i+1].second==stage_calls[i].second+1)h2_follows_h1=true;
        require(h2_follows_h1,"the second half must start from the staged first half and its record");
        staged_hooks.after_solve=[](const Model&,const std::any&,EvolutionStep& step,double,std::any& out)->std::string {
          step.luminosity_balance=1.;out=777;return "";
        };
        staged_control.audit_failure_is_fatal=true;
        calls=1;attempts.clear();staged={controller_initial,dt,0,0};staged.carry=0;
        const auto corrupt=evolve(staged,atmosphere,staged_control,staged_hooks);
        require(!corrupt.requested_age_reached && staged.accepted==0 && staged.model.age==controller_initial.age
            && std::any_cast<int>(staged.carry)==0 && !attempts.empty() && !attempts.front().audit_pass,
            "the final post-stage energy audit must reject a corrupt completion transactionally");
        calls=1;
      }
      // An optional extrapolation must never turn a valid half-step result
      // into a failed evolution. Exercise actual controller fallbacks.
      fail_all=false;calls=1;control.audit_failure_is_fatal=false;
      state={controller_initial,dt,0,0};
      const auto ordinary=evolve(state,atmosphere,control,hooks);
      require(ordinary.requested_age_reached,"extrapolation control did not finish");
      const auto reference=state;
      {
        // A mixed-region assessment can reject a converged trial at a moving
        // boundary. Retry from the unchanged valid model, rather than ending
        // the entire track. An invalid starting model must still stop.
        auto assessment_hooks=hooks;
        std::size_t assessments=0;
        assessment_hooks.assess=[&](const Model&,std::span<const std::array<double,3>>) {
          if(++assessments==2)throw std::domain_error("test moving mixing boundary");
        };
        calls=1;attempts.clear();state={controller_initial,dt,0,0};
        const auto assessed=evolve(state,atmosphere,control,assessment_hooks);
        require(assessed.requested_age_reached && state.rejected==1,
            "trial assessment must recover by reducing the step");
        require(!attempts.front().accepted && !attempts.front().audit_pass
            && attempts.front().message=="model assessment: test moving mixing boundary",
            "trial assessment failure must be recorded accurately");
        require(attempts[1].start_age==controller_initial.age && attempts[1].dt==dt/2,
            "failed assessment changed the retained state or retry duration");
        assessment_hooks.assess=[](const Model&,std::span<const std::array<double,3>>) {
          throw std::domain_error("test invalid initial model");
        };
        calls=1;attempts.clear();state={controller_initial,dt,0,0};
        const auto invalid=evolve(state,atmosphere,control,assessment_hooks);
        require(!invalid.requested_age_reached && state.accepted==0 && state.rejected==0
            && attempts.empty() && invalid.stop_reason=="test invalid initial model",
            "invalid initial model must stop before any stellar trial");
      }
      {
        // Forecasting a near-cap interval must change only its successor's
        // duration, not the accepted state or its physical checks.
        const auto measured=evolve_step(controller_initial,physics,atmosphere,dt,options);
        require(measured.converged && measured.abundance_change>0,"missing measured cap reference");
        auto capped=control;capped.maximum_steps=1;capped.maximum_dt=10*dt;
        capped.target_age=controller_initial.age+3*dt;
        capped.step.max_abundance_change=1.5*measured.abundance_change;
        EvolutionState plain{controller_initial,dt,0,0},forecast=plain;
        calls=1;const auto p=evolve(plain,atmosphere,capped,hooks);
        capped.abundance_step_target=.5;
        calls=1;const auto f=evolve(forecast,atmosphere,capped,hooks);
        require(p.accepted_this_invocation==1 && f.accepted_this_invocation==1
            && plain.rejected==0 && forecast.rejected==0,"cap forecast changed first-interval acceptance");
        require(forecast.next_dt<plain.next_dt && forecast.next_dt<dt,
                "cap forecast did not shorten the proposed next interval");
        require(forecast.model.age==plain.model.age,"cap forecast changed accepted age");
        for(std::size_t i=0;i<plain.model.size();++i) {
          require(hooks.species_difference(plain.model.comp[i],forecast.model.comp[i])<1e-12,
                  "cap forecast changed the accepted composition");
          for(const auto v:{Var::lnr,Var::lnrho,Var::lnT})
            require(std::abs(plain.model.y[i][v]-forecast.model.y[i][v])<1e-12,
                    "cap forecast changed accepted structure");
        }
        capped.abundance_step_target=1.1;bool invalid=false;
        try{(void)evolve(forecast,atmosphere,capped,hooks);}catch(const std::invalid_argument&){invalid=true;}
        require(invalid,"invalid cap target accepted");
      }
      {
        // A convergence failure should limit later proposals without changing
        // the accepted state. An audit-only failure must not create that cap.
        auto remembered=control;remembered.maximum_steps=2;
        remembered.maximum_dt=2*dt;remembered.target_age=controller_initial.age+4*dt;
        auto memory_hooks=hooks;std::size_t configurations=0;
        memory_hooks.configure_step=[&](const Model&,EvolutionOptions& selected) {
          if(++configurations==1) {
            selected.max_coupling_iterations=1;
            selected.coupling_stop_tolerance=1e-30;
            selected.relaxation.max_iterations=0;
            selected.relaxation.residual_tolerance=1e-30;
            selected.relaxation.correction_tolerance=1e-30;
          }
        };
        EvolutionState plain{controller_initial,dt,0,0},forecast=plain;
        calls=1;attempts.clear();
        const auto p=evolve(plain,atmosphere,remembered,memory_hooks);
        require(!attempts.empty() && !attempts.front().converged,
                "missing injected convergence failure");
        remembered.convergence_failure_fraction=.85;
        configurations=0;calls=1;attempts.clear();
        const auto f=evolve(forecast,atmosphere,remembered,memory_hooks);
        require(p.accepted_this_invocation==2 && f.accepted_this_invocation==2
            && plain.rejected==1 && forecast.rejected==1,
                "failure memory changed the checked acceptance path");
        require(forecast.model.age==plain.model.age && forecast.next_dt<plain.next_dt
            && std::abs(forecast.next_dt/(.85*dt*1.02)-1)<1e-12,
                "failure memory did not cap and gradually release the next interval");
        for(std::size_t i=0;i<plain.model.size();++i) {
          require(hooks.species_difference(plain.model.comp[i],forecast.model.comp[i])<1e-12,
                  "failure memory changed an already accepted composition");
          for(const auto v:{Var::lnr,Var::lnrho,Var::lnT})
            require(std::abs(plain.model.y[i][v]-forecast.model.y[i][v])<1e-12,
                    "failure memory changed an already accepted structure");
        }
        // Recover a remembered ceiling faster only after quiet accepted
        // intervals; a larger-error interval interrupts that sequence.
        remembered.maximum_steps=3;
        remembered.convergence_failure_quiet_steps=1;
        remembered.convergence_failure_quiet_error=1;
        remembered.convergence_failure_quiet_growth=1.25;
        forecast={controller_initial,dt,0,0};configurations=0;calls=1;attempts.clear();
        const auto recovered=evolve(forecast,atmosphere,remembered,memory_hooks);
        require(recovered.accepted_this_invocation==3 && forecast.rejected==1
            && std::abs(forecast.next_dt/(.85*dt*1.25*1.25)-1)<1e-12,
                "quiet intervals did not release the old failure ceiling");
        remembered.convergence_failure_quiet_error=1e-100;
        forecast={controller_initial,dt,0,0};configurations=0;calls=1;attempts.clear();
        const auto noisy=evolve(forecast,atmosphere,remembered,memory_hooks);
        require(noisy.accepted_this_invocation==3 && forecast.rejected==1
            && std::abs(forecast.next_dt/(.85*dt*1.02*1.02)-1)<1e-12,
                "nonquiet intervals incorrectly released the failure ceiling");
        remembered.convergence_failure_quiet_steps=0;
        remembered.convergence_failure_quiet_error=.25;
        remembered.maximum_steps=2;
        for(double growth:{.99,std::numeric_limits<double>::infinity()}) {
          remembered.convergence_failure_quiet_growth=growth;bool invalid_quiet=false;
          try{(void)evolve(forecast,atmosphere,remembered,hooks);}catch(const std::invalid_argument&){invalid_quiet=true;}
          require(invalid_quiet,"invalid quiet-memory recovery accepted");
        }
        remembered.convergence_failure_quiet_growth=1.25;
        remembered.convergence_failure_fraction=0;
        plain={controller_initial,dt,0,0};forecast=plain;calls=0;
        const auto audit_plain=evolve(plain,atmosphere,remembered,hooks);
        remembered.convergence_failure_fraction=.85;calls=0;
        const auto audit_memory=evolve(forecast,atmosphere,remembered,hooks);
        require(audit_plain.accepted_this_invocation==2 && audit_memory.accepted_this_invocation==2
            && plain.next_dt==forecast.next_dt && plain.model.age==forecast.model.age,
                "an audit-only rejection created a convergence cap");
        remembered.convergence_failure_memory_growth=std::numeric_limits<double>::infinity();
        bool invalid=false;
        try{(void)evolve(forecast,atmosphere,remembered,hooks);}catch(const std::invalid_argument&){invalid=true;}
        require(invalid,"unbounded convergence-memory growth accepted");
      }
      {
        // Land on a nearby requested age with a checked enlarged interval,
        // while retaining the hard maximum duration and ordinary rejection.
        auto endpoint=control;endpoint.maximum_steps=1;endpoint.maximum_dt=2*dt;
        endpoint.target_age=controller_initial.age+1.02*dt;
        EvolutionState plain{controller_initial,dt,0,0};calls=1;attempts.clear();
        const auto stopped=evolve(plain,atmosphere,endpoint,hooks);
        require(!stopped.requested_age_reached && attempts.size()==1 && attempts[0].dt==dt,
                "disabled endpoint adjustment changed the interval");
        endpoint.target_sliver_fraction=.05;
        EvolutionState joined{controller_initial,dt,0,0};calls=1;attempts.clear();
        const auto done=evolve(joined,atmosphere,endpoint,hooks);
        require(done.requested_age_reached && attempts.size()==1
            && attempts[0].dt==1.02*dt && attempts[0].accepted
            && attempts[0].audit_pass && attempts[0].error_norm<=1,
                "near-target interval must reach its age through all ordinary checks");
        endpoint.maximum_dt=dt;
        EvolutionState limited{controller_initial,dt,0,0};calls=1;attempts.clear();
        const auto capped=evolve(limited,atmosphere,endpoint,hooks);
        require(!capped.requested_age_reached && attempts.size()==1 && attempts[0].dt==dt,
                "endpoint adjustment exceeded the maximum interval");
        endpoint.maximum_dt=2*dt;
        EvolutionState retried{controller_initial,dt,0,0};calls=0;attempts.clear();
        const auto retry=evolve(retried,atmosphere,endpoint,hooks);
        require(retry.accepted_this_invocation==1 && retried.rejected==1 && attempts.size()==2
            && !attempts[0].accepted && attempts[0].dt==1.02*dt
            && attempts[1].start_age==controller_initial.age && attempts[1].dt==.51*dt,
                "enlarged failed trial must retry from the unchanged star at half duration");
        for(double invalid_fraction:{-.01,.11,std::numeric_limits<double>::infinity(),
                                    std::numeric_limits<double>::quiet_NaN()}) {
          endpoint.target_sliver_fraction=invalid_fraction;bool refused=false;
          try{(void)evolve(retried,atmosphere,endpoint,hooks);}
          catch(const std::invalid_argument&){refused=true;}
          require(refused,"invalid endpoint fraction accepted");
        }
      }
      control.richardson_extrapolation=true;
      bool missing_assessment=false;
      try {(void)evolve(state,atmosphere,control,hooks);}
      catch(const std::invalid_argument&) {missing_assessment=true;}
      require(missing_assessment,"extrapolation ran without a physical assessment");
      for(bool throws:{false,true}) {
        std::size_t assessed=0;
        hooks.assess_extrapolated=[&](const EvolutionState&,const EvolutionStep&,const EvolutionStep&,
            const EvolutionStep&,const Model&,const std::vector<std::array<double,3>>&,double)->std::string {
          ++assessed;if(throws)throw std::domain_error("injected unsupported candidate");
          return "injected decline";
        };
        calls=1;state={controller_initial,dt,0,0};
        const auto fallback=evolve(state,atmosphere,control,hooks);
        require(fallback.requested_age_reached && assessed>0 && fallback.richardson_accepted==0
          && fallback.richardson_declined>0,"extrapolation assessment did not fall back");
        require(state.model.comp==reference.model.comp && state.metal_heat_rates==reference.metal_heat_rates,
                "declining extrapolation changed abundances or heat history");
        for(std::size_t i=0;i<state.model.size();++i)for(std::size_t k=0;k<NVAR;++k)
          require(state.model.y[i][static_cast<Var>(k)]==reference.model.y[i][static_cast<Var>(k)],
                  "declining extrapolation changed the retained half-step result");
      }
      hooks.assess_extrapolated=[](const EvolutionState&,const EvolutionStep&,const EvolutionStep&,
          const EvolutionStep&,const Model&,const std::vector<std::array<double,3>>&,double){return std::string{};};
      calls=1;state={controller_initial,dt,0,0};
      const auto extrapolated=evolve(state,atmosphere,control,hooks);
      require(extrapolated.requested_age_reached && extrapolated.richardson_accepted>0,
              "controller did not accept an assessed admissible extrapolation");

      // Compare a complete accuracy cycle with the same six tightly checked
      // intervals. A failed relaxed solve must be retried tightly at the same
      // age and duration, before it can force a shorter physical interval.
      control.target_age=controller_initial.age+6*dt;
      control.minimum_growth=control.maximum_growth=1.;
      calls=1;attempts.clear();state={controller_initial,dt,0,0};
      const auto tight_cycle=evolve(state,atmosphere,control,hooks);
      require(tight_cycle.requested_age_reached,"tight cycle control failed");
      const auto cycle_reference=state;
      control.relaxed_intervals=2;control.relaxed_accuracy_factor=5;
      bool injected_relaxed_failure=false;
      hooks.configure_step=[&](const Model&,EvolutionOptions& selected) {
        if(!injected_relaxed_failure && selected.relaxation.residual_tolerance>
            options.relaxation.residual_tolerance) {
          selected.relaxation.residual_tolerance=1e-300;
          selected.relaxation.max_iterations=1;
          injected_relaxed_failure=true;
        }
      };
      calls=1;attempts.clear();state={controller_initial,dt,0,0};
      const auto cycle=evolve(state,atmosphere,control,hooks);
      require(cycle.requested_age_reached && injected_relaxed_failure,"periodic accuracy cycle failed");
      require(attempts.size()==6 && attempts.front().accuracy_factor==1
          && attempts.back().accuracy_factor==1 && attempts[3].accuracy_factor==1,
          "initial, periodic or final tight accuracy was skipped");
      require(attempts[1].tightened_after_trial && attempts[1].accuracy_factor==1
          && attempts[1].dt==dt && attempts[1].accepted,
          "failed relaxed solve was not recovered tightly at the original duration");
      require(attempts[2].accuracy_factor==5 && attempts[4].accuracy_factor==5,
          "quiet intervals did not use relaxed accuracy");
      for(std::size_t i=0;i<state.model.size();++i) {
        for(const auto v:{Var::lnr,Var::lnrho,Var::lnT})
          require(std::abs(state.model.y[i][v]-cycle_reference.model.y[i][v])<1e-6,
                  "periodic accuracy changed the control structure excessively");
        require(hooks.species_difference(state.model.comp[i],cycle_reference.model.comp[i])<1e-7,
                "periodic accuracy changed control fuel excessively");
      }

    }
    std::cout<<std::setprecision(17)<<"{\"outcome\":\"passed\",\"scope\":\"analytic EOS/grey coupled 0.5 solar mass test with trace-D injection; not a physical track\""
      <<",\"face_luminosities\":"<<face_luminosities(initial)
      <<",\"full_half_structure_error\":"<<time_error<<",\"maximum_first_law_error\":"<<first_law
      <<",\"maximum_mass_defect_error\":"<<mass_error<<",\"mean_initial_D\":"<<initial_D
      <<",\"mean_final_D\":"<<final_D<<",\"cpu_seconds\":"<<double(std::clock()-start)/CLOCKS_PER_SEC<<"}\n";
    return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

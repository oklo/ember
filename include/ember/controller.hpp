#pragma once
#include "ember/evolution.hpp"
#include "ember/evolution_state.hpp"
#include <array>
#include <functional>
#include <limits>
#include <string_view>

namespace ember {
struct EvolutionAudit {
  bool pass{};
  double maximum_species_error{}, mass_error_surface{}, source_error{}, first_law{};
  double mass_roundoff_surface{};
};

struct EvolutionControlOptions {
  EvolutionOptions step{};
  double target_age{};
  double maximum_dt{};
  double structure_tolerance{1e-4}, species_tolerance{1e-8}, energy_tolerance{.005};
  double safety_factor{.8}, minimum_growth{.5}, maximum_growth{1.5};
  double minimum_error{1e-8}, rejection_factor{.5};
  // Optional next-step prediction from the last converged full-step abundance
  // change. A fraction of the unchanged cap leaves room for rate evolution.
  // Zero disables it. Every attempted interval retains all acceptance checks.
  double abundance_step_target{};
  // Optional memory of a trial that failed to converge. Completed trials rejected by the error norm or audit
  // do not enter the memory. Zero disables it.
  // Later accepted intervals are capped at this fraction of the smallest such failed duration; the remembered
  // duration then grows by convergence_failure_memory_growth per accepted interval, so the cap relaxes as the
  // star evolves. This only shortens trials; every acceptance check is unchanged.
  double convergence_failure_fraction{};
  double convergence_failure_memory_growth{1.02};
  // Optional (0 = off): after this many consecutive accepted intervals with error norm <= quiet_error since the
  // last convergence failure, the remembered duration grows by quiet_growth instead (a difficulty that has
  // passed stops pinning smooth evolution). Any new convergence failure restarts the count.
  std::size_t convergence_failure_quiet_steps{};
  double convergence_failure_quiet_error{.25},convergence_failure_quiet_growth{1.25};
  // Optional (0 = off): when a trial would end within this fraction of its own duration before the requested age,
  // extend it to that age instead of leaving a sliver interval.
  double target_sliver_fraction{};
  std::size_t maximum_consecutive_rejections{8};
  std::size_t maximum_steps{500};
  double maximum_cpu_seconds{std::numeric_limits<double>::infinity()};
  bool audit_failure_is_fatal{true};
  bool predict_structure{false};
  bool richardson_extrapolation{false};
  // Optional accuracy cycle. The first, last and every (N+1)th interval use
  // the supplied tolerances. Others may use factor times the time and local
  // solve tolerances. Nuclear-power and conservation limits never change.
  std::size_t relaxed_intervals{};
  double relaxed_accuracy_factor{1};
};

struct EvolutionAttempt {
  double start_age{}, dt{}, error_norm{1e30};
  bool converged{}, audit_pass{}, accepted{};
  double accuracy_factor{1};
  bool tightened_after_trial{};
  std::string message;
  // Full step, first half and second half, respectively.
  std::array<EvolutionAudit, 3> audits{};
  std::array<std::size_t, 3> held_boundary_faces{};
  std::array<double, 3> held_boundary_margin{};
};

// The controller owns time stepping. Physics selection, validity checks and
// output are supplied by the caller; none of them depends on a command line.
// Callbacks may reject an unsupported state by throwing. The returned state
// then remains the last accepted state, with the failure in the result.
struct EvolutionControlHooks {
  std::function<const Physics&(const Model&)> physics;
  // Optional state-dependent selection before a solve. The second half
  // interval uses its own starting model, including any exhausted isotope.
  std::function<void(const Model&, EvolutionOptions&)> configure_step;
  std::function<double(const Composition&, const Composition&)> species_difference;
  std::function<EvolutionAudit(const Model&, const EvolutionStep&, double)> audit;
  std::function<void(const Model&, std::span<const std::array<double, 3>>)> assess;
  // Empty means the candidate passes; any reason declines it in favor of h2.
  // Required when Richardson is enabled. The controller retains every time check.
  std::function<std::string(const EvolutionState&, const EvolutionStep&, const EvolutionStep&,
      const EvolutionStep&, const Model&, const std::vector<std::array<double, 3>>&, double)> assess_extrapolated;
  std::function<double()> cpu_seconds;
  std::function<bool(std::string_view)> terminal_failure;
  std::function<void(const EvolutionAttempt&)> attempted;
  // Optional stage applied after each trial solve (full, first half, second half) to that path's own copy:
  // start is the path's starting model, carry_in its starting record. Return empty on success or a refusal
  // reason (the trial is then not converged). The path's nuclear/inventory audit is taken before this stage.
  // The second half starts from the staged first half and its record; acceptance adopts the second half's record.
  std::function<std::string(const Model& start,const std::any& carry_in,EvolutionStep& step,double dt,std::any& carry_out)> after_solve;
  // Called at the starting state (dt=error=0), then after each acceptance.
  std::function<void(const EvolutionState&, double dt, double error)> accepted;
};

struct EvolutionControlResult {
  bool requested_age_reached{};
  std::size_t accepted_this_invocation{};
  std::string stop_reason;
  std::size_t richardson_accepted{}, richardson_declined{};
};

EvolutionControlResult evolve(EvolutionState&, const Atmosphere&,
    const EvolutionControlOptions&, const EvolutionControlHooks&);
} // namespace ember

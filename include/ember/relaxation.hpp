#pragma once
#include "ember/atmosphere.hpp"
#include "ember/structure.hpp"
#include <string>
#include <vector>
#include <limits>

namespace ember {

struct RelaxationOptions {
  std::size_t max_iterations{50};
  std::size_t max_backtracks{24};
  double residual_tolerance{1e-9};
  double correction_tolerance{1e-8};
  double max_log_step{0.2};
  double max_luminosity_step{0.5};  // fraction of each point's fixed luminosity unit
  // Opt-in parallel zone evaluation. All supplied physics providers must
  // permit concurrent const evaluation. Boundaries and reductions stay serial.
  std::size_t zone_threads{1};
  // Optional global thermal-balance stopping check, relative to surface L.
  // Applied for time-dependent solves; zero keeps the local checks alone.
  double luminosity_balance_tolerance{};
  // Scale the luminosity correction and its damping limit by the initial
  // surface flux. Local equation residuals keep their per-node scales.
  bool surface_luminosity_correction{};
  // Use surface luminosity as the fixed unit for all energy rows and flux
  // corrections. The separate integrated energy-balance check still applies.
  bool surface_luminosity_scale{};
  // In solid-bearing zones, update thermal energy and invert for T during
  // line search. This follows latent heat across a narrow freezing interval.
  bool phase_energy_coordinate{};
  // With the energy coordinate: E is C0 and concave across crystal appearance.
  // When the E-linear move exceeds the T-linear Newton move by phase_kink_ratio
  // (a node leaving coexistence overshoots by the heat-capacity ratio), use the
  // T-linear move, which stops next to the kink for relinearization. The merit
  // need not decrease on crossing a kink: at most phase_kink_nonmonotone such
  // steps per solve may raise it, by at most phase_kink_merit_growth, and none
  // after one that gains less than 10% in merit or correction a step later.
  // Convergence tests are unchanged.
  bool phase_kink_chop{};
  // At a confirmed crossing also keep the Newton pressure: density on that isobar.
  bool phase_kink_isobar{};
  double phase_kink_ratio{30};
  std::size_t phase_kink_nonmonotone{8};
  double phase_kink_merit_growth{1e4};
  // Optional flux correction budget in the selected luminosity unit. Zero
  // uses correction_tolerance; geometric and thermal corrections keep theirs.
  double luminosity_correction_tolerance{};
};

struct RelaxationIteration {
  double residual{}, correction{}, damping{}, linear_error{};
};

struct RelaxationResult {
  Model model;  // last accepted state, including on failure; input is never modified
  bool converged{};
  std::size_t iterations{};  // accepted Newton updates
  std::size_t kink_chops{};  // accepted node updates stopped at a phase kink
  double residual{}, correction{std::numeric_limits<double>::infinity()};
  double luminosity_balance{};
  std::string message;
  std::vector<RelaxationIteration> history;
};

// Damped Newton solve on a fixed mass mesh and fixed composition. dt<=0 is
// static; positive dt uses a fixed previous model on exactly the same mesh.
// Does not advance age, burn composition, remesh, or choose a time step.
// Invalid inputs/initial physics throw. Numerical nonconvergence is returned
// explicitly, with diagnostics and the last accepted model.
RelaxationResult relax(const Model& initial, const Physics&, const Atmosphere&,
                       const RelaxationOptions& = {}, double dt = 0.0,
                       const Model* prev = nullptr);

} // namespace ember

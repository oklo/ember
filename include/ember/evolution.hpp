#pragma once
#include "ember/relaxation.hpp"
#include <span>
#include <utility>

namespace ember {
using MixingRegions = std::vector<std::pair<std::size_t,std::size_t>>; // [first,last), includes isolated points
std::vector<double> nodal_mass_weights(const Model&);
// Change from the previous abundances mass-averaged over the specified
// instantaneous regions. Measures burning and transport after prescribed
// homogenization; it does not modify either state or replace time-error checks.
double abundance_change_after_mixing(const Model& previous,
    const std::vector<Composition>& next,const MixingRegions&);

MixingRegions schwarzschild_mixing_regions(const Model&,const Physics&);
MixingRegions convective_mixing_regions(const Model&,const Physics&,std::size_t threads=1);
// Per-face (grad_rad-grad_ad-B)/grad_ad of the convective_mixing_regions criterion (positive = mixing face);
// -infinity where either cell may not mix as a fluid.
std::vector<double> convective_stability_margins(const Model&,const Physics&,std::size_t threads=1);
// Implicit pp burning with instantaneous homogeneous mixing within each
// supplied connected region. Isolated points burn locally. Metals are inert.
std::vector<Composition> burn_and_mix(const Model& thermal,const Model& previous,
    const Nuclear&,const MixingRegions&,double dt,double tolerance=1e-13);
// Slow mixing coefficients at mesh faces, cm^2/s. Diffusive heat transport
// remains radiative+conductive in these Ledoux-stable layers.
std::vector<double> secular_mixing_diffusivities(const Model&,const Physics&);
// Conventional Ledoux/Schwarzschild MLT, using the same thermal luminosity
// and microscopic heat split as structure. No temperature cutoff is applied.
// The composition-to-buoyancy ratio diagnoses the closure approximation;
// it is not a proof of a consistent parcel treatment at large composition
// gradients (see docs/CONVECTION_COMPOSITION_CHECK.md).
struct ConvectiveMixingFace {
  double diffusivity{},velocity{},length{},buoyancy_contrast{},composition_term{};
};
std::vector<ConvectiveMixingFace> convective_mixing_faces(const Model&,const Physics&,std::size_t threads=1);
// (4 pi r^2 rho)^2 D / Delta m, in g/s, including selected slow mixing.
std::vector<double> finite_mixing_conductances(const Model&,const Physics&);
// Conservative backward-Euler diffusion and burning, with instantaneous
// convection collapsed into mass-weighted regions. Zero exterior flux.
std::vector<Composition> burn_and_transport(const Model& thermal,const Model& previous,
    const Nuclear&,const MixingRegions&,const std::vector<double>& diffusivity,
    double dt,double tolerance=1e-13);

// Finite choices currently require the physical-metal CN solver, matching
// total-species heat, and volume-face luminosities. Initial-D microscopic
// transport still needs its isotope-aware provider; it is not omitted here.
enum class ConvectiveMixing { instantaneous, finite_implicit, finite_lagged };
struct EvolutionOptions {
  RelaxationOptions relaxation{};
  // Optional starting structure on the same mass mesh. Composition, age and
  // thermal history still come from the accepted previous model.
  const Model* initial_structure_guess{};
  // Include the local implicit-burning response in the structure iteration.
  // Final structure, mixing and conservation checks use the original physics.
  bool linearized_burning{false};
  // Depth-two Anderson acceleration of intermediate composition and heat
  // guesses. Final structure and conservation checks remain unchanged.
  bool coupling_acceleration{false};
  // Use looser intermediate metal-species solves while structure and heat
  // are changing; restore the original precision before accepting a step.
  // Finite convection retains the original species precision throughout.
  bool inexact_species_iterations{false};
  std::size_t max_coupling_iterations{30};
  double abundance_tolerance{1e-12};
  // Optional tighter correction bound when instantaneous convection joins
  // the entire star into one abundance unknown. Zero uses the bound above.
  // This is a solver setting, independent of the global inventory audit.
  double homogeneous_abundance_tolerance{};
  // Optional local correction and cell-continuity bound for physical-metal
  // CN transport. Zero retains the original bounds. Integrated inventory,
  // binding energy and outer coupling tolerances remain independent.
  double metal_species_local_tolerance{};
  double metal_species_tolerance_scale_years{};
  double metal_species_stall_tolerance{};
  // Optional: adaptive initial line-search damping in the metal species solve (same acceptance test).
  bool species_adaptive_damping{false};
  // Species binding-energy residual as a fraction of emitted energy.
  // The driver applies the same explicit budget in its independent audit.
  double inventory_energy_tolerance{1e-8};
  // Optional outer composition bound, independent of the inner species and
  // inventory solves. Zero retains the abundance tolerance above.
  double coupling_stop_tolerance{};
  // Test the final equations once composition has settled, even if the
  // partition or carried-heat iteration has not. A failed verification
  // continues coupling; the final partition and all audits still apply.
  bool verify_coupling_candidate{false};
  // Final structure verification after the last composition update. Zero
  // retains the corresponding relaxation tolerance.
  double verification_residual_tolerance{},verification_correction_tolerance{};
  double max_abundance_change{.001};
  // Exclude prescribed instantaneous homogenization from the abundance cap.
  // Finite mixing keeps the original pointwise cap, irrespective of this flag.
  bool abundance_cap_after_mixing{false};
  // Convergence of total-species enthalpy transport outside the local thermal
  // Jacobian, normalized at each face to max(|L_lo|,|L_hi|,1e-12*max|L|).
  double material_heat_tolerance{1e-10};
  ConvectiveMixing convective_mixing{ConvectiveMixing::instantaneous};
  // In a finite mode, collapse only convective faces with either endpoint
  // cooler than this temperature (K). Zero leaves all faces finite.
  // This selects a mixing approximation, not a microscopic validity limit;
  // exposed interfaces must still satisfy the chosen transport provider.
  double instantaneous_mixing_below_T{};
  // Finite convection only: accept a step when the instantaneous mixing partition (cool regions) is unchanged after
  // final verification, without also freezing the hot finite-diffusion faces' convective flags. Their MLT
  // conductance vanishes continuously (v ~ sqrt(Ledoux excess)) at a marginal face, so a flag flip there does not
  // change the returned mixing materially. Off by default (full partition required).
  bool finite_partition_instantaneous_only{false};
  // Optional (0 = unchanged): cap the species solve's integrated (closed-star) balance tolerance, otherwise
  // 0.1*abundance_tolerance, so that a converged species solve also passes the interval inventory audit (whose
  // tolerance is typically 10x tighter). Without it, large steps fail that audit at random and are repeated.
  double species_integrated_balance_tolerance{0};
  // Finite convection only, optional (0 = off): the innermost cells whose temperature lies within this logarithmic
  // drop of the central value form one conservatively mixed region (species solve and group shares). Temperature,
  // not density, sets the extent: a burning composition step makes the central density jump (~1e-4) while T and P
  // stay smooth. Within q ~ 1e-10..1e-7 the frozen-structure trial pressure of a composition difference otherwise
  // exceeds the ~1e-8 hydrostatic step and drives spurious face fluxes the species Newton cannot converge.
  double central_mixing_temperature_drop{0};
  // Hard bound on that artificial central region: its total (nodal-weight) mass fraction is at most this value
  // (identity recorded). Existing instantaneous regions are never split, and a central region
  // already supplied by ordinary convection is left unchanged.
  double central_mixing_maximum_mass_fraction{1e-6};
  // Finite convection only, optional (0 = off): a face whose instantaneous-partition classification has reversed this
  // many times within one coupling iteration lies on a sub-cell marginal boundary (each choice moves the converging
  // structure to the other side). It keeps its start-of-step classification for the rest of that step: a one-step
  // lag of a sub-cell boundary, so the final partition check also uses the held classification. Only faces with
  // |convective_stability_margins| <= boundary_hold_margin are held, at most boundary_hold_maximum_faces per step;
  // others keep the ordinary iteration and step control. Equations and inventory/energy audits are unchanged, step
  // doubling measures the effect, and held faces are reported.
  std::size_t boundary_reversal_hold{0};
  // Prefer the mixed classification at a held marginal face. This changes
  // the unresolved boundary choice, while keeping the same margin and audits.
  bool boundary_hold_mixed{false};
  double boundary_hold_margin{.03};
  std::size_t boundary_hold_maximum_faces{1};
  // Accepted total face rates from the preceding interval, matching previous.
  // A lagged finite coefficient needs these to recover the previous thermal
  // luminosity. Only an exactly homogeneous initial model can omit them:
  // its macroscopic species flux is zero. Save these with production restarts.
  std::span<const SpeciesVector> previous_species_heat_rates;
  std::span<const std::array<double,3>> previous_metal_heat_rates;
};
// Numerical composition blocks, including single cells. Radiative faces
// always separate blocks, independently of the temperature selection.
MixingRegions instantaneous_mixing_regions(const Model&,const Physics&,const EvolutionOptions&);
// The central-region rule alone (pure; used by instantaneous_mixing_regions): merge the leading whole regions whose
// cells all lie within temperature_drop in lnT of the centre and within maximum_mass_fraction of the star's mass.
MixingRegions merge_central_region(const MixingRegions&,const Model&,double temperature_drop,double maximum_mass_fraction);
struct EvolutionStep {
  Model model; // previous model on failure; never a partially accepted step
  bool converged{};
  std::size_t coupling_iterations{};
  std::size_t held_boundary_faces{}; // faces held by boundary_reversal_hold in this step
  double held_boundary_margin{};     // largest |stability margin| throughout the held solve
  std::string message;
  double residual{},correction{},abundance_residual{};
  // Largest abundance change under the selected cap's mixing convention.
  // Available after convergence for predicting the next trial duration.
  double abundance_change{};
  double material_heat_residual{};
  // Rates held by the final converged thermal solve; empty for providers that
  // do not request total-species enthalpy. Together with model these reproduce
  // its thermal residuals. The outer residual above bounds their update.
  std::vector<SpeciesVector> total_species_rates;
  // H1, He3 and total Z for an explicitly selected moving-metal provider.
  std::vector<std::array<double,3>> total_metal_species_rates;
  // Relative discrete first-law and nuclear rest-mass audits for this step.
  // Zero nuclear release reports zero mass imbalance (cold no-burning limit).
  double luminosity_balance{},nuclear_mass_balance{},convective_mass_fraction{};
  double nuclear_luminosity{},gravitational_luminosity{},neutrino_luminosity{};
  double thermal_neutrino_luminosity{}; // positive sink; separate from nuclear neutrinos
  // Untracked trace radioactivity (deposited, and escaping neutrinos). It is
  // in the first-law balance but not in the tracked-species rest-mass audit.
  double radioactive_luminosity{},radioactive_neutrino_luminosity{};
  std::size_t mixed_regions{};
  // Largest |B|/q^2 at an active convective face; diagnostic, not an error bound.
  double convection_composition_ratio{};
  std::size_t convection_composition_face{};
};
// Converged block iteration of burning/mixing and implicit thermal structure.
// Fixed baryonic mass mesh; the selected convection criterion and optional
// slow/microscopic transport participate in the same update. No remeshing.
EvolutionStep evolve_step(const Model&,const Physics&,const Atmosphere&,double dt,
                          const EvolutionOptions& = {});
// Re-solve structure after a split composition update, keeping its bulk
// abundances and total face rates fixed. Energy uses the original interval's
// starting state. The caller must check source inventories, mixing regions
// and timestep convergence; this does not recouple species transport.
EvolutionStep complete_thermal_step(const Model& previous,const EvolutionStep& proposed,
    const Physics&,const Atmosphere&,double dt,const RelaxationOptions& = {});
} // namespace ember

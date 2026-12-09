#pragma once
#include "ember/proton_screening.hpp"
#include "ember/phase_equilibrium.hpp"

namespace ember {
enum class HHePhase { liquid, solid };
struct HHePhaseOptions {
  HydrogenFreezing hydrogen_freezing=HydrogenFreezing::off;
  bool nonlinear_mixing=true;
  bool solid_number_entropy=false;
  // Optional assessment through XH=.30; quantum and trace-metal limits remain.
  bool mixed_hydrogen_extension=false;
  // Proton admission and supercooled-liquid comparison limit shared with the
  // cold-He branches that evaluate these phases (ColdHeliumOptions).
  double ultratrace_hydrogen=1e-5;
  double maximum_liquid_gamma=250;
  bool bc22_proton_extension=false;   // see ColdHeliumOptions
  bool proton_exchange_extension=false;   // see ColdHeliumOptions
  bool cold_trace_hydrogen=false;   // see ColdHeliumOptions
  bool dilute_hydrogen_band=false;  // see ColdHeliumOptions
  bool trace_quantum_extension=false;  // see ColdHeliumOptions
  bool crystal_quantum_extension=false; // see ColdHeliumOptions
  // Conditional OCP proton melting reference: shared liquid polarization, or
  // a melting-matched crystal correction. These remain phase approximations.
  // With mixed_hydrogen_extension, assess solid candidates through XH=.80.
  ProtonPolarization proton_polarization=ProtonPolarization::phase_specific;
};
// Explicit, fully ionized H/He3/He4 phases with trace GS98 metals.
// Coordinates and units are those of PhasePotential. Includes ideal mixing,
// relativistic electrons, Coulomb screening, quantum ions and optional PC13
// classical H/He mixing. Energy is relative to separated ions and electrons;
// radiation, atomic binding and table-matching terms are absent.
// All derivatives through third order are supplied, including three
// composition derivatives needed by the phase-equilibrium material response.
//
// Assessed domain: rho >= 1000 g/cm3, 0 < XH <= 0.20 (.30 with the explicit
// mixed-hydrogen extension; .80 with shared proton polarization), positive He isotopes,
// 0 < Z <= 1e-6 in comparison phases; helium quantum and bounded proton
// limits also apply.
// A solid branch is a candidate for equilibrium selection, never permission
// to force this composition to crystallize. The H crystal extrapolation
// suppresses its higher classical anharmonic terms; quantum mixing remains
// an approximation. No stellar EOS selects these branches automatically.
PhasePotential hhe_phase_potential(const PhaseCoordinates&,HHePhase,
                                   const HHePhaseOptions& = {});
// Solid minus liquid at the same state, with the same derivatives. Computes
// only the terms that differ; electron and ideal-mixture terms cancel. Both
// branches must be supported. Useful when attaching phases to a common EOS
// reference without computing and subtracting two large free energies.
PhasePotential hhe_phase_difference(const PhaseCoordinates&,
                                    const HHePhaseOptions& = {});
} // namespace ember

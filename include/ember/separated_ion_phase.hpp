#pragma once
#include "ember/composition.hpp"
#include "ember/eos_helmholtz.hpp"
#include "ember/gs98_mixture.hpp"

namespace ember {
// Dense enriched-core approximation: one ideal-mixing liquid in pressure
// equilibrium with immiscible pure crystals. Uses the common OCP potentials,
// Gamma-200 liquid continuation, reduced classical anharmonic crystal terms,
// Sommerfeld thermal electrons and electron exchange/correlation. Hydrogen
// and He3 remain in the liquid. Mixed crystals/nonideal metal mixing are not
// included. This is not selected automatically by an EOS.
struct SeparatedIonPhase {
  // Correction to homogeneous liquid F/T, per gram, in the standard material
  // channels (value; H,He3,Z gradients; their six Hessian entries).
  std::array<HelmholtzJet,10> correction{};
  // Total solid mass fraction and derivatives in lnT,lnrho,H,He3,Z.
  std::array<double,6> solid{};
  // Fraction of each species retained in liquid: H,He3,He4, then GS98 order.
  std::array<double,3+gs98_metals.size()> liquid_fraction{};
};
// Currently assessed for 0.1--5 MK, rho=20000--60000 g/cm3, Z<=0.9,
// XH<=1e-5, X3<=1e-3. A nonzero H+He3 reservoir is required. Uses the same
// fixed C/N pattern and inert shares as Composition::metal_species_fraction.
// At appearance/disappearance of a crystal, F is C1; higher derivatives are
// one-sided equilibrium responses. The caller must resolve that phase event.
// Optional cubic reuse on fixed lnT/ln(ne) grids. Zero retains exact
// evaluation; maximum spacings are 1e-3 for ions and 2.5e-4 for electron
// thermal/exchange-correlation terms. Zero-temperature electrons stay exact.
SeparatedIonPhase separated_ion_phase(double T,double rho,const Composition&,
    double ion_spacing=0,double electron_spacing=0,double helium_impurity=0,double helium_width=0,double helium_tm_match=0);
// Lower assessed temperature of the separated core model (cold continuation may lower it).
extern double separated_ion_phase_minimum_T;
void validate_separated_ion_phase(double T,double rho,const Composition&);
} // namespace ember

#pragma once
#include <limits>
#include "ember/eos_helmholtz.hpp"

namespace ember {
// Trace metals in pressure-ionized H/He envelope material. Their uncertain
// charge state has negligible bulk thermodynamic weight at this abundance;
// this does not assess microscopic metal diffusion or phase-weight models.
inline constexpr double hhe_envelope_maximum_metals=1e-4*(1+16*std::numeric_limits<double>::epsilon());
// Dilute GS98 metals in H/He comparison phases and their warm EOS anchors.
// Comparison phases can enrich the ordinary envelope; see docs/DENSE_EOS.md.
// Species splitting/summation may move an exact boundary value by a few ULPs.
// Use the same representation allowance in phase and warm-anchor checks.
inline constexpr double hhe_comparison_maximum_metals=1e-4*(1+16*std::numeric_limits<double>::epsilon());
// Quantum addition to an otherwise classical liquid-ion free energy.
// Baiko & Chugunov (2022), equations 33–34, linearly mixed at a common
// electron density. The leading Wigner–Kirkwood mixture limit is exact.
// Beyond that limit linear mixing is an approximation, not a mixture fit.
// Returned channels: F/T, H/He3/Z gradients, symmetric Hessian, with all
// thermal derivatives through total degree three. Composition replaces He4.
// No electron quantum, radiation, screening, or classical ion term is added.
std::array<HelmholtzJet,10> ion_quantum_liquid_jets(
    double T,double rho,const Composition&,std::size_t channels=10);
// Apply the same domain checks without evaluating any free-energy derivatives.
void validate_ion_quantum_liquid(
    double T,double rho,const Composition&,std::size_t channels=10);
namespace detail {
// The same correction for one pure species (unit mass fraction), F/T per mass, at ln T and ln n_e,
// without domain guards (callers apply their own). Used by the cold He liquid mixture.
HelmholtzJet bc22_liquid_quantum_per_mass(double logT,double logne,double A,double Z);
}
} // namespace ember

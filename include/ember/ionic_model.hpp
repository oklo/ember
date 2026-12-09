#pragma once
#include "ember/eos_helmholtz.hpp"

namespace ember {
enum class IonicModel { source, pc13 };

// Replace the approximate fully ionized FreeEOS Coulomb component by the
// PC13 liquid component, including the derivatives of its bounded weight.
// Returns an addition to material F/T; no ideal or quantum term is added.
std::array<HelmholtzJet,10> dense_ionic_correction(double T,double rho,
                                                const Composition&);
inline constexpr const char* pc13_ionic_identifier=
    "pc13_minus_freeeos_fully_ionized.rho100_1000.theta025_100.gamma1_2.v1";
} // namespace ember

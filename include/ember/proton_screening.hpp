#pragma once
#include "ember/hydrogen_freezing.hpp"
#include "ember/eos_helmholtz.hpp"
#include <stdexcept>

namespace ember {
enum class ProtonPolarization { phase_specific, shared_liquid, melting_matched };
constexpr bool ocp_proton_reference(ProtonPolarization mode) {
  return mode != ProtonPolarization::phase_specific;
}
inline void validate_proton_polarization(ProtonPolarization mode, HydrogenFreezing freezing) {
  if(mode == ProtonPolarization::melting_matched && freezing != HydrogenFreezing::screened_rs200)
    throw std::invalid_argument("melting_matched proton polarization requires screened_rs200 hydrogen freezing");
}
// F/T correction to shared-liquid proton screening, with density derivatives.
// Preserves the conditional OCP melting curve; see DENSE_EOS.md.
HelmholtzJet proton_crystal_screening_delta(double logT, double logne);
} // namespace ember

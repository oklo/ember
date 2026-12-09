#pragma once
namespace ember {
// Conditional dense-hydrogen models. Neither is a calibrated H/He phase
// diagram. The calibrated branch matches one screened-proton melting point.
// Off preserves the original material domain and phase potential.
enum class HydrogenFreezing { off, unshifted, screened_rs200 };
constexpr bool hydrogen_freezing_enabled(HydrogenFreezing model) {
  return model != HydrogenFreezing::off;
}
} // namespace ember

#pragma once
#include "ember/conduction.hpp"
#include <array>

namespace ember {

// Normal molecular hydrogen, Assael et al. (2011), Eqs. 2 and 3.
// Returns K, dK/dlnT and dK/dlnrho in cgs; rho is atomic-mass density.
// Critical enhancement is omitted. The bounded 100--2000 K, rho<=0.202
// g/cm^3 implementation includes extrapolation above the reference's
// 1000 K / 100 MPa validation range; assess it with the scale option.
std::array<double,3> molecular_hydrogen_conductivity(double T, double rho);

// Replace fully ionized electron conduction in the cold, neutral H envelope.
// Dense-core conduction is unchanged. This is a bounded approximation, not
// an electron-neutral collision or pressure-ionization calculation.
class MolecularHydrogenConduction final : public Conduction {
public:
  explicit MolecularHydrogenConduction(const Conduction&, double scale = 1);
  OpacityState eval(double T, double rho, const Composition&) const override;
  std::optional<Opacity::DensityRange> density_range(double T, const Composition&) const override;
  const char* name() const override { return "molecular hydrogen envelope and ionized interior"; }
private:
  const Conduction& source_;
  double scale_;
};
} // namespace ember

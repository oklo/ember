#pragma once
#include "ember/envelope_atmosphere.hpp"
#include <memory>

namespace ember {
// Lower pressure of the quantum envelope join (dyn/cm2); upper limit keeps the ratio 11/6.
extern double envelope_quantum_band_low;

// Additive Gibbs potentials at common gas pressure, with radiation included once.
// Tables contain G/(R T) on the atomic-mass basis; evaluation converts to baryon
// mass. He3 and trace D use the classical equal-number isotope approximation.
// Optional ideal GS98 metals are neutral or fully ionized; these are declared
// approximations, not an ionization or phase-separation calculation. Component
// additivity omits nonideal H/He mixing and needs an uncertainty assessment.
class GibbsEnvelope final : public EnvelopeThermodynamics {
public:
  // Optional joins (K) below which each cold source continues as the ideal gas plus its excess at the
  // join, K e^{-x} + L + x M (x = ln T/Tj, C2 at Tj); admitted for T >= 300 K, P <= 3e9 dyn/cm2. 0 = off.
  struct Files {
    std::string hydrogen, helium, hydrogen_warm, helium_warm;
    double hydrogen_low_join{},helium_low_join{};
    // Assessed cold H continuation: quantum liquid at high pressure,
    // matched to the source at 30000 K. Restricted to H-dominated states.
    // Also admits the low-temperature excess continuation at T>=600 K,
    // P<=6e9 dyn/cm2. Off preserves the original source domains.
    bool cold_hydrogen_extension{false};
  };
  explicit GibbsEnvelope(const Files&,EnvelopeMetals = EnvelopeMetals::reject);
  ~GibbsEnvelope();
  struct Thermodynamics { State pressure; double entropy, energy; };
  // Total pressure and thermodynamics, including photons.
  Thermodynamics evaluate(double T, double P, const Composition&) const;
  // Gas pressure and material thermodynamics, for interior table generation.
  Thermodynamics evaluate_gas(double T, double gas_pressure, const Composition&) const;
  State at_pressure(double lnT, double lnP, const Composition&, double& guess) const override;
  double rho_from_PT(double T, double P, const Composition&, double rho_guess=0) const override;
private:
  Thermodynamics evaluate_impl(double T, double P, const Composition&, bool radiation) const;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace ember

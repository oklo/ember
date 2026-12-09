#pragma once
#include "ember/composition.hpp"
#include <string>
#include <vector>

namespace ember {
// Heating by the long-lived radioactive inventory of the initial metals, after
// neutrino escape. The isotopes are trace and untracked: they change neither
// the EOS nor the transported species. Their number per gram of metal follows
// a fixed solar pattern (Asplund et al. 2009, meteoritic where noted, with
// terrestrial isotope fractions) normalized to that pattern's Z = 0.0134, so
// the initial inventory is fixed. Spatial allocation follows the conserved
// non-CN metal mass, with a normalization computed from the initial composition.
// All metals are assumed to move together (the single Ember metal coordinate).
//
// Only measured transitions are included. Each carries its deposited and
// escaping energy for a fully ionized, degenerate medium:
//  - alpha: full Q deposited (daughter ground state);
//  - beta-: mean electron energy deposited; Pauli blocking is neglected and
//    requires reassessment when the Fermi energy approaches the beta spectrum;
//  - 2nu double beta: summed electron energy, taken as 0.35 Q (0.30-0.40 Q),
//    plus de-excitation gammas for measured excited-0+ branches;
//  - electron capture: continuum capture leaves no atomic vacancy, so only the
//    daughter's gamma cascade is deposited. 2nu double electron capture to the
//    ground state deposits nothing here (an upper bound in a neutral atom is
//    twice the K binding energy, < 0.1 MeV); it enters the neutrino ledger only.
// The in-plasma electron-capture rate scales with the electron density at the
// nucleus; electron_capture_rate_factor carries that declared sensitivity.
// Bound-state beta decay has no bound final states after pressure ionization.
struct RadioactiveRates {
  // erg/g/s. The metal rate multiplies the conserved carrier and initial scale.
  double deposited_per_metal{},neutrino_per_metal{};
  double deposited_per_mass{},neutrino_per_mass{};  // optional proton decay
  bool active() const {return deposited_per_metal!=0 || deposited_per_mass!=0
      || neutrino_per_metal!=0 || neutrino_per_mass!=0;}
};
struct RadioactiveEnergy {
  // Energy over a specified interval, erg/g of initial metals or total mass.
  double deposited_per_metal{},neutrino_per_metal{};
  double deposited_per_mass{},neutrino_per_mass{};
};
// With explicit CN masses, this is the transported inert-metal coordinate.
// A fixed-metal composition without explicit CN uses its fixed Z coordinate.
double radioactive_carrier(const Composition&);
double radioactive_inventory_scale(const Composition& initial);
struct RadioactiveOptions {
  double electron_capture_rate_factor{1};
  // Conditional baryon decay, off by default (stable baryons). Heating only:
  // the corresponding mass and composition loss is not modelled, so it is
  // supported only below 0.01 of proton_lifetime_years (less than 1% mass loss).
  double proton_lifetime_years{0};
  double proton_deposited_fraction{.8};
};
class RadioactiveHeating {
 public:
  static constexpr const char* identifier=
      "radioactive.finite_inventory.A09_terrestrial_isotopes.PT25_2nu.ionized.interval_inert_metals.v2";
  struct Branch {double fraction,deposited_MeV,neutrino_MeV;};
  struct Nuclide {
    std::string name,mode,basis;
    double log_eps,isotope_fraction,half_life_years;
    std::vector<Branch> branches;
    int parent{-1};  // nuclide whose decay produces this one
  };
  explicit RadioactiveHeating(RadioactiveOptions={});
  // Rates at an object age (s). Exact Bateman solutions for the chains.
  RadioactiveRates rates(double age_seconds) const;
  // Finite-interval deposition and neutrino escape, including daughter feeding.
  // Duration is supplied separately to preserve short intervals at large ages.
  RadioactiveEnergy interval_energy(double age_seconds,double duration_seconds) const;
  RadioactiveRates average_rates(double age_seconds,double duration_seconds) const;
  // Analytic decays per gram of metal between two ages, times released energy
  // (deposited + neutrino), erg per gram of metal. Ledger reference for tests.
  double released_per_metal(double age0_seconds,double age1_seconds) const;
  double number_per_metal(std::size_t k,double age_seconds) const;
  double decays_per_metal(std::size_t k,double age_seconds) const;  // cumulative since formation
  double initial_per_metal(std::size_t k) const {return initial_[k];}
  double decay_constant(std::size_t k) const {return lambda_[k];}  // 1/s, includes any EC factor
  const std::vector<Nuclide>& nuclides() const {return table_;}
  const RadioactiveOptions& options() const {return options_;}
 private:
  std::vector<Nuclide> table_;std::vector<double> initial_,lambda_;
  RadioactiveOptions options_;
  std::vector<std::vector<std::size_t>> paths(std::size_t k) const;
  double interval_decays(std::size_t k,double age_seconds,double duration_seconds) const;
};
} // namespace ember

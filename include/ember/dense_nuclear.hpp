#pragma once
#include "ember/composition.hpp"

namespace ember {

// Yakovlev et al. (2006), uniform-mixture phenomenological rates. The high
// choice is a sensitivity scenario, not a rigorous bound for light impurities.
enum class DenseNuclearModel { none, uniform_optimal, uniform_high };
void set_dense_nuclear_model(DenseNuclearModel);
DenseNuclearModel dense_nuclear_model();
// Scenario multiplier on the dense (pycnonuclear) molar rate; 1 = published uniform-mixture rate.
void set_dense_nuclear_rate_scale(double scale);
double dense_nuclear_rate_scale();
// Paired-proton mode for trace H (0 = off): rate per volume ~ n_p, scale s relative to the pure-H-like rate per proton.
void set_dense_nuclear_pairing(double scale);
double dense_nuclear_pairing();

struct NuclearPair {
  double charge1{},charge2{},mass1{},mass2{}; // masses in atomic mass units
  double s0{}; // MeV barn; constant low-energy S factor
};
struct NuclearRateResponse {
  double molar_rate{}; // N_A <sigma v>, no symmetry or abundance factors
  double dlnrate_dlnT{},dlnrate_dlnRho{};
  std::array<double,NSPEC> dlnrate_dX{};
};
// Fully ionized background, normalized abundances for physical evaluation.
// Unconstrained abundance partials extend number densities linearly in X.
// This supplies a coefficient only; existing networks retain their exact
// stoichiometry, nuclear mass differences and neutrino accounting.
NuclearRateResponse dense_nuclear_rate(double T,double rho,const Composition&,
                                      const NuclearPair&,DenseNuclearModel);

} // namespace ember

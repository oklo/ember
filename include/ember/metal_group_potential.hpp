#pragma once
#include "ember/eos_helmholtz.hpp"
#include "ember/collision_transport.hpp"
#include "ember/cold_helium_base.hpp"
#include <vector>

namespace ember {
// Free-energy contribution from independent metal groups.
// Free-energy correction for metal groups departing from the fixed GS98 pattern:
//   dF/T = F_an(groups)/T - F_an(GS98 pattern at the same total Z)/T   (per gram),
// with F_an the complete fully ionized linear-mixing potential at common n_e used by the cold dense core:
// translational ideal ions, classical Coulomb liquid (FITION9, optional consistent continuation), electron
// polarization (FSCRliq8), Baiko-Chugunov quantum ions, relativistic Fermi-Dirac ideal electrons (exact) and
// electron exchange-correlation (EXCOR7), plus the EOS ideal-mixing convention R sum n ln n (n = X/A, potassium excluded).
// dF = 0 identically at the pattern, and its pattern-weighted group gradient vanishes there, so the production
// total-Z potential, forces and enthalpies are recovered. Metals are treated as fully ionized; partial ionization
// and nonlinear mixing are not represented (report, do not silently extend).
struct MetalGroupState {
  double X{},Y3{};                 // He4 = 1 - X - Y3 - sum(Zg)
  std::vector<double> Zg;          // group mass fractions
};
struct MetalGroupPotentialOptions {double liquid_continuation_gamma=0;};
// Composition variables: X, Y3, Z_1..Z_G (He4 compensates). Thermal entries [i][j] are d/dlnT^i d/dlnrho^j.
struct MetalGroupCorrection {
  HelmholtzJet value{};                                           // i+j <= 3
  std::vector<std::array<std::array<double,3>,3>> gradient;       // [variable][i][j], i+j <= 2
  std::vector<std::vector<std::array<std::array<double,2>,2>>> hessian; // [v][w][i][j], i+j <= 1
  std::vector<bool> defined;   // composition channel exists (absent H or He3: false, entries NaN)
};
// Domain of the correction: the production dense-core liquid domain (cold_helium_validate with the given options:
// He-dominated, pressure-ionized density floor, degenerate electrons, Baiko-Chugunov He-isotope and hydrogen
// quantum limits, liquid helium coupling). Metals are treated as fully ionized; no solid branch. Throws outside.
void metal_group_correction_domain(double T,double rho,const Composition&,const ColdHeliumOptions&);
MetalGroupCorrection metal_group_free_energy_correction(double T,double rho,const MetalGroupState&,
    const MetalGroupDefinition&,const MetalGroupPotentialOptions& = {});
// The same linear-mixing potential for one explicit species set (for checks): fractions per species.
struct LinearMixingSpecies {double mass_number{},charge{};bool mixing=true;};
MetalGroupCorrection linear_mixing_potential(double T,double rho,const std::vector<LinearMixingSpecies>&,
    const std::vector<double>& fractions,const std::vector<std::vector<double>>& d_fraction_d_variable,
    const MetalGroupPotentialOptions& = {});
// Physical groups from a composition with the explicit CN ledger (CNMassConvention::explicit_metal_mass):
// C = {C12, C13} at ledger weights, N = {N14}; the inert remainder Z - (12 y12 + 13 y13 + 14 y14) is split over the
// non-C/N GS98 elements into O, Ne, Fe and a rigid residual R (renormalized GS98 weights). Optional trace Pb
// (mass fraction pb_over_Z * Z, mean mass number 207.3, charge pb_charge) is drawn pattern-weighted from R.
// Group order: C, N, O, Ne, Fe, R[, Pb]; first_trace is the Pb index when present.
MetalGroupDefinition ledger_metal_groups(const Composition&,std::vector<double>& group_fractions,
    double pb_over_Z=0,double pb_charge=54);
// Metal-group feedback: Helmholtz jets (F/T per gram, the material_jets convention: value, H, He3, Z, HH,
// HHe3, HZ, He3He3, He3Z, ZZ) to ADD to a fixed-pattern EOS for a composition carrying inert_group_shares:
//   dF = F(pattern C/N + inert groups at the shares) - F(pattern C/N + inert groups at the GS98 pattern shares)
// with the complete linear-mixing potential of metal_group_free_energy_correction (electrons at each mixture's own
// Ye, ions, Coulomb, polarization, quantum ions, exchange, mixing). Identically zero (bitwise) at pattern shares;
// zero-sized (all entries 0) without shares, without an explicit CN ledger, or for inert < minimum_inert (the
// correction scales with Z; drained cells are omitted). Composition channels scale the fixed C/N pattern with Z
// and keep the inert-group shares fixed. Thermal orders: value i+j<=3, first composition derivatives i+j<=2, second
// composition derivatives i+j<=1 (higher entries 0). Metals are treated as fully ionized.
std::array<HelmholtzJet,10> inert_group_eos_correction(double T,double rho,const Composition&,std::size_t channels,
    const MetalGroupPotentialOptions& = {},double minimum_inert=1e-10);
// Optional reuse of inert_group_eos_correction. For an identical composition (all abundances, CN ledger,
// shares) and channel count, the exact correction is evaluated at the nearest point of a grid of spacing h in
// (ln T, ln rho) and extended by its Taylor polynomial (value: total order 3; every returned entry is the exact
// derivative of that polynomial, so the reused free energy is thermodynamically self-consistent). h = 0 disables.
// verify=true also evaluates the exact correction and records the largest absolute difference of each channel's value.
void set_group_correction_reuse(double h,bool verify=false);
struct GroupCorrectionReuse {std::size_t hits{},exact{};double worst_value_error{},worst_pressure_error{};};
GroupCorrectionReuse group_correction_reuse_statistics();
} // namespace ember

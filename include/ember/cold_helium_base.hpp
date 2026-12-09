#pragma once
#include "ember/proton_screening.hpp"
#include "ember/ion_quantum.hpp"
#include <cmath>
#include <algorithm>
#include "ember/eos_helmholtz.hpp"
#include <functional>

namespace ember {
// Dense liquid H/He/GS98 mixture: relativistic degenerate electrons through T^2,
// classical Coulomb ions, electron polarization and exchange-correlation,
// and the Baiko-Chugunov quantum-ion correction at a common electron density.
// Crystallization is optional and assumes no element fractionation.
// See docs/DENSE_EOS.md for domains and approximations.
// Log-smooth (C1) admission ramp: 1 for x <= full, 0 for x >= none.
inline double trace_quantum_ramp(double x,double full,double none) {
  if(!(x>full))return 1.;
  if(x>=none)return 0.;
  const double u=(std::log(x)-std::log(full))/(std::log(none)-std::log(full));
  return 1-u*u*(3-2*u);
}
// Comparison phases may enrich dilute metals; their caller supplies the same
// metal limit used by the phase potential. Ordinary material keeps Z <= 1e-4.
inline double trace_hydrogen_quantum_bound(double base,double X,double Z,bool extension,bool cold=false,
    double metal_limit=hhe_envelope_maximum_metals,bool band=false) {
  if(!(extension && Z<=metal_limit))return base;
  if(cold&&band)return base+16;
  // The cold option keeps its full ceiling to X = 9e-5 so phase-tangent trials of dilute H stay admitted.
  return cold?base+16*trace_quantum_ramp(X,9e-5,1e-4):base+4*trace_quantum_ramp(X,3e-5,1e-4);
}
// Optional dilute comparison range. The phase selector also requires a
// free-energy margin where this range, rather than the old bound, admits a
// competing liquid. This is an approximation for trace protons in helium.
inline double dilute_hydrogen_band_bound(double base,double X,double Z,bool band,double metal_limit=hhe_envelope_maximum_metals) {
  return band&&Z<=metal_limit?std::max(base,8+20*trace_quantum_ramp(X,6e-4,1e-3)):base;
}
inline double helium_isotope_quantum_bound(double A,double Y3,bool extension) {
  return extension && A==3.?30+10*trace_quantum_ramp(Y3,1e-6,1e-5):30.;
}
inline bool proton_liquid_domain(double rs,double gamma,double exchange,bool extension,bool exchange_extension=false,HydrogenFreezing freezing=HydrogenFreezing::off) {
  // Optional correlated-liquid approximation with an ideal-Fermi sensitivity model.
  // The occupied-state assessment motivates this domain; crystal exchange rates
  // do not calibrate the liquid. See docs/DENSE_EOS.md.
  // Jones & Ceperley (1996) provide an independent liquid-energy comparison
  // near rs=200 through Gamma=140. The optional continuation to Gamma=160
  // stays below the measured OCP melting interval, but has no independent
  // mixture heat-capacity calibration. See docs/results/proton_liquid160_oct6.json.
  // This remains an approximation for mixtures
  // and exchange; it does not certify their heat capacity or phase diagram.
  if(extension && exchange_extension && rs>=200. && gamma>=30.
      && gamma<=(hydrogen_freezing_enabled(freezing)?320.:160.)
      && exchange<=(hydrogen_freezing_enabled(freezing)?3.:.9))return true;
  return rs>=200. && gamma<=(extension?120.:60.) && exchange<=(extension?.3:.2);
}
// Proton quantum ceiling inside the covered liquid domain.
inline double proton_liquid_quantum_ceiling(bool exchange_extension,
    HydrogenFreezing freezing=HydrogenFreezing::off) {
  return exchange_extension?(hydrogen_freezing_enabled(freezing)?45.:18.):10.;
}
// Optional deep-crystal admission for both He isotopes: theta <= 30 + 50 c(Gamma_He), c a log-smooth ramp
// that is 0 for Gamma_He <= 300 and 1 for Gamma_He >= 400. The bcc crystal free energy (harmonic lattice
// HLfit12, zero point, ANHBC with its T->0 coefficients) is defined there; the liquid fit only enters as
// a comparison branch whose soft-min weight is negligible (liquid - solid >= 1.5 kT per ion vs width 0.005).
inline double helium_isotope_quantum_bound(double A,double Y3,bool trace_extension,double gamma_he,bool crystal_extension) {
  const double trace=helium_isotope_quantum_bound(A,Y3,trace_extension);
  return crystal_extension?std::max(trace,30+50*(1-trace_quantum_ramp(gamma_he,300,400))):trace;
}
struct ColdHeliumOptions {
  // Optional early dense-core overlap, assessed through the warm liquid
  // (T >= 0.8 MK). Other regions retain their original source and joins.
  bool enriched_core=false;
  // Optional separated pure crystals in the enriched-core overlap only.
  // enriched_core_options clears enriched_core while retaining this flag;
  // the ordinary envelope branch is unchanged. See separated_ion_phase.hpp.
  bool separated_core_phase=false;
  // Optional numerical reuse of liquid/crystal ion potentials in that core.
  // Zero is exact; spacing in lnT/ln(ne) is bounded by 1e-3.
  double core_ion_spacing=0;
  // Share of He4 kept out of the pure He4 crystal as an ideal liquid solute.
  // Zero is the original nearly pure-substance melting (see separated_ion_phase).
  double core_helium_impurity=0;
  // Width in kT per He4 ion of the canonical two-state soft-min of He4-liquid and He4-crystal
  // branches. Zero keeps the sharp equilibrium onset.
  double core_helium_width=0;
  bool cold_envelope_softmin=false;
  // Scale (0--1) of the He crystal offset matching the core melting curve to the envelope model.
  double core_helium_tm_match=0;
  // Temperature floor of the separated core; below 1e5 K requires core_helium_width (see REPORT).
  double core_minimum_temperature=1e5;
  // Independent optional grid for electron thermal/exchange-correlation
  // terms in the phase calculation. Zero is exact; maximum is 2.5e-4.
  double core_electron_spacing=0;
  // Used by the early overlap so thermal-response derivatives remain
  // continuous at its edges. Existing joins default to the C2 polynomial.
  bool third_derivative_join=false;
  // Optional deep-solid crystal continuation: beyond an anchor at He-isotope theta = continuation_theta where
  // the smooth phase minimum is verified solid-dominated (D/W <= -continuation_margin, Gamma_He >= 400), the phase
  // term is the crystal limit (one potential, no extrapolated liquid comparison). Requires Gamma_He >= 400,
  // 500 <= r_s,i <= 1.2e5 and theta <= continuation_theta_max. Default off.
  bool crystal_continuation=false;
  double continuation_theta=60,continuation_margin=40,continuation_theta_max=1e4;
  // Optional metal-depleted, fully ionized H/He transition below 300 kK.
  // The existing helium-core join and phase response are unchanged.
  bool dense_transition=false;
  // Optional colder application of the same analytic liquid to nearly metal-free
  // H-rich layers: aligned A/T+B to the source at hydrogen_layer_cold/hot, used below them for
  // rho >= hydrogen_layer_rho_full, joined in ln rho from hydrogen_layer_rho_zero. Pressure ionization
  // is assessed down to hydrogen_layer_min_T. Requires dense_transition (it nests inside it).
  bool hydrogen_layer=false;
  double hydrogen_layer_cold=7e4,hydrogen_layer_hot=9e4,hydrogen_layer_rho_zero=15,hydrogen_layer_rho_full=20,
      hydrogen_layer_min_T=1e4;
  // Default liquid-only host limit. Metals can move a mixture phase boundary
  // above the pure-helium melting temperature; this is not a phase criterion.
  double max_mixture_hydrogen=.20,max_mixture_metals=.16,max_helium_gamma=130;
  double minimum_density=1e3;
  // Use the tabulated envelope below minimum_density, and join the dense
  // potential smoothly in ln rho before reaching this density (g/cm3).
  double density_join_full=3e3;
  double maximum_electron_temperature_ratio=.05;
  // Beyond Tp,H/T=4, ordinary H additionally requires Z<=1e-4, ion rs>=200,
  // Gamma_H<=60 and n_H lambda_H^3/2<=0.2. The selected phase model
  // is also applied in the dense transition; unsupported H-rich solids refuse.
  // Six is a backstop, not a claim of support for every mixture up to six.
  double maximum_hydrogen_quantum=6;
  // Dilute hydrogen (mass fraction <= trace_hydrogen) may reach a larger T_p,H/T: its per-ion
  // quantum model spread changes the native diffusion force by <=3.8e-3 (99th percentile)
  // and the local heat capacity by ~X (docs/DENSE_EOS.md).
  double trace_hydrogen=1e-3,maximum_trace_hydrogen_quantum=8;
  // Further dilute-H range assessed with the optional mixture phase model.
  // Trace-metal coexistence can enrich the liquid to X=1e-5 while remaining
  // in the dilute regime. Metal-rich mixtures retain the assessed X<=1e-6 range.
  double ultratrace_hydrogen=1e-5,maximum_ultratrace_hydrogen_quantum=12;
  // Set on the liquid material evaluated inside the H/He equilibrium phase model: it is a branch of that
  // mixture phase model, so it shares the model's ultratrace admission (otherwise its trace limit, 8, applies).
  bool phase_model_branch=false;
  // Supercooled-liquid comparison limit of the H/He equilibrium phase model (its liquid branch and
  // the solid-minus-liquid difference). Raising it changes no stable-phase free energy.
  double phase_liquid_gamma=250;
  // Optional proton-liquid extension, including trace H: BC22 at r_s >= 200 to
  // theta_H <= 10, Gamma_H <= 120 and exchange parameter <= 0.3 (assessed: 6, 60 and 0.2).
  // The small-r_s/high-Gamma artifact of the fit lies at r_s <= 25; PIMC support is r_s >= 600.
  bool bc22_proton_extension=false;
  // Optional solver-only warm start of the H/He equilibrium phase-tangent search from earlier converged
  // competitors (falls back to the full multi-seed search; physics and acceptance unchanged).
  bool phase_warm_start=false;
  // Minimum free-energy margin (kT/ion) of the trace-metal H/He comparison. Negative admits a
  // metastable dissolved-H single solid down to that excess.
  double hhe_trace_margin=.1;
  // Optional numerical reuse in the H/He equilibrium provider (0 = off): translate cached single-phase answers of
  // identical composition over this ln T / ln rho radius (see eos_hhe_equilibrium.cpp). Not a physics change.
  double phase_reuse_radius=0;
  // Optional (requires bc22_proton_extension): Coulomb-suppressed proton exchange. Where rs_H >= 200 and
  // 30 <= Gamma_H <= 160, admits n_H lambda_H^3/2 <= 0.9 and theta_H <= 18. Admission only.
  bool proton_exchange_extension=false;
  // Optional (requires trace_quantum_extension): ultratrace-H ceiling 12 + 16 s(X), i.e. theta_H <= 28 for
  // X <= 9e-5 (s: log-smooth ramp to 0 at X = 1e-4). Admission only; the BC22 term stays regular (C_v,q -> -3k) and enters in proportion to X.
  bool cold_trace_hydrogen=false;
  // Requires cold_trace_hydrogen; extends the comparison range to X<=1e-3.
  // A newly admitted liquid must have |tangent excess| >= 0.1 R_gas T.
  bool dilute_hydrogen_band=false;
  // Sensitivity arm (default 0): explicit ideal-Fermi exchange free energy s kT xi/2^(5/2) per proton,
  // xi = n_e lambda_H^3/2 at the linear-mixing common electron density. s = 1 is an unsuppressed second-virial comparator, not a proved error bound.
  double proton_exchange_scale=0;
  // Optional trace-species quantum extension (default off). Dilute H (Z <= 1e-4) is admitted to
  // theta_H <= 12 + 4 s(X) and He3 to theta <= 30 + 10 s3(Y3), with s, s3 log-smooth ramps that are 1
  // for X <= 3e-5 (Y3 <= 1e-6) and 0 for X >= 1e-4 (Y3 >= 1e-5). Admission only: the BC22 terms are
  // unchanged and regular there (C_v,q -> -3k); their uncertainty enters in proportion to abundance.
  bool trace_quantum_extension=false;
  // Optional deep-crystal He quantum admission (see helium_isotope_quantum_bound). Default off.
  bool crystal_quantum_extension=false;
  // Optional: warm H/He liquid window judged by the mixture coupling Gamma_e<Z^5/3> (see ion_phase.cpp).
  bool warm_liquid_mixture_coupling=false;
  // Conditional dense H/He liquid interval: Gamma_mix <=165, joined by175.
  // This is not a quantum-mixture phase diagram. Other domain checks remain.
  bool interface_liquid_window=false;
  // Conditional liquid coverage: compare all sampled supported solids through Xs=.2.
  // Unknown richer solids and unsampled minima remain an explicit uncertainty.
  bool hhe_liquid_composition_extension=false;
  // Optional equilibrium solid/liquid comparison through XH=.30, using
  // the same quantum OCP and classical mixture potentials. Requires the
  // conditional liquid extension; quantum-mixture uncertainty remains.
  bool hhe_mixed_solid_extension=false;
  // Optional same-composition solid for nearly pure He well below melting.
  // Full at Gamma_He >=350 and XH+He3+Z <=2e-6, C2 joins from Gamma=300
  // and to impurity fraction 5e-6. Omits trace liquid segregation; does not
  // widen the original solid EOS's quantum or density limits.
  bool hhe_trace_solid=false;
  // Conditional dense-proton liquid/crystal approximation, including a
  // bounded trace-metal comparison if the unrestricted phase search fails.
  HydrogenFreezing hydrogen_freezing=HydrogenFreezing::off;
  // Thermodynamic sensitivity for gradual latent-heat release; not an error bound.
  double interface_latent_scale=0;
  double join_cold=5e5,join_hot=8e5;
  // Core matching adds F = T*a(rho,c) + b(rho,c). Below join_cold, replace
  // a by a_ref + (a-a_ref)*h(ln T), where a_ref uses density_join_full and h
  // falls from 1 to 0 across this many decades. This removes the matching
  // term's cold thermal pressure. Energy b and the other joins are unchanged.
  // Optional approximation: the transition changes heat capacity; 0 disables it.
  double alignment_entropy_fade=0;
  // The narrow X=0.01--0.05 overlap introduces a non-convex composition
  // potential between the differently aligned sources. This broader overlap
  // retains positive H/He3 curvature in the assessed liquid transition.
  double hydrogen_join_full=.005,hydrogen_join_zero=.20;
  // Optional same-composition crystallization (ion_phase.hpp, ion_mixture_phase_difference_jets):
  // a soft minimum of the liquid and a solid solution of the per-species bcc branches, width
  // phase_width k per ion. It replaces max_helium_gamma by the supercooled-liquid limit below and adds
  // nothing where Gamma_He < minimum_solid_gamma. Metal fractionation and precipitation are not included.
  // Classical-liquid continuation coupling (detail/ion_ocp_components.hpp); 0 keeps FITION9 at all couplings.
  // Applies to every species' liquid in both the base and the phase difference.
  double liquid_continuation_gamma=0;
  bool mixture_phase=false;
  // Set classical A2cl=A3cl=0 for the H crystal constituent only. Retain the
  // quantum terms and all He/metal terms; the non-trace H solid guard remains.
  bool reduced_hydrogen_anharmonic=false;
  // H/He mixing corrections in both liquid and solid branches. Metal cross
  // terms remain omitted. The unsupported non-trace-H solid guard is unchanged.
  bool nonlinear_hhe_mixing=false;
  double phase_width=.005,minimum_solid_gamma=90,max_phase_helium_gamma=250;
  // Admit colder trace-H crystals when the liquid weight is below exp(-16).
  // The same solid-solution equations apply; the He-isotope fitted ranges
  // (including Tp/T <= 30) and all other material limits remain in force.
  bool deep_solid=false;
  // Conditional OCP melting reference, with shared-liquid or melting-matched
  // crystal screening. Both require mixed coverage; see proton_screening.hpp.
  ProtonPolarization hhe_proton_polarization=ProtonPolarization::phase_specific;
};
// Options for the nested 3--5 MK enriched-core join. The liquid-only option
// joins at rho=30000--35000; separated crystals use rho=20000--30000.
inline constexpr double enriched_core_minimum_temperature=8e5;
inline double enriched_core_temperature_floor(const ColdHeliumOptions& o) {
  return o.separated_core_phase?o.core_minimum_temperature:enriched_core_minimum_temperature;
}
ColdHeliumOptions enriched_core_options(const ColdHeliumOptions&);
// Domain of that optional overlap; unchanged source regions are unaffected.
void enriched_core_validate(double T,double rho,const Composition&,const ColdHeliumOptions&);
// Material F/T and its thermal, density and composition derivatives. Radiation and
// ideal mixing are supplied once by the surrounding EOS.
using ColdHeliumTable=std::function<std::array<HelmholtzJet,10>(double,double,const Composition&,std::size_t)>;
std::array<HelmholtzJet,10> cold_helium_material_jets(double T,double rho,const Composition&,
    std::size_t channels=10,const ColdHeliumOptions& = {});
// G=a(rho,X)+b(rho,X)/T matches the two potentials at both temperature anchors.
// Its density/composition dependence carries model differences below the join;
// it is not merely an energy-zero convention. The cold heat capacity is retained.
std::array<HelmholtzJet,10> cold_helium_alignment_jets(const ColdHeliumTable&,double T,double rho,
    const Composition&,std::size_t channels=10,const ColdHeliumOptions& = {});
std::array<HelmholtzJet,10> cold_helium_joined_jets(const ColdHeliumTable&,double T,double rho,
    const Composition&,std::size_t channels=10,const ColdHeliumOptions& = {});
void cold_helium_validate(double T,double rho,const Composition&,const ColdHeliumOptions& = {});
// Product of C2 temperature, density and hydrogen weights; zero returns the original EOS.
double cold_helium_join_weight(double T,double rho,const Composition&,const ColdHeliumOptions& = {});
// H/He transition: temperature weight 200--300 kK, density weight 300--600 g/cm3.
// Pressure-ionized at rho >= 300, with rho <= 6000 and Z <= 1e-4.
// Temperature support follows the independent degeneracy, liquid and quantum
// limits: ordinary H uses the bounded T_p,H/T <= 6 liquid extension, dilute H the core trace limit (default 8).
// Both source anchors and any fractionally weighted source must remain supported.
double dense_hhe_transition_weight(double T,double rho);
void dense_hhe_transition_validate(double T,double rho,const Composition&,const ColdHeliumOptions&);
std::array<HelmholtzJet,10> dense_hhe_transition_jets(const ColdHeliumTable&,double T,double rho,
    const Composition&,std::size_t channels,const ColdHeliumOptions&);
double hydrogen_layer_weight(double T,double rho,const ColdHeliumOptions&);
void hydrogen_layer_validate(double T,double rho,const Composition&,const ColdHeliumOptions&);
std::array<HelmholtzJet,10> hydrogen_layer_jets(const ColdHeliumTable&,double T,double rho,
    const Composition&,std::size_t channels,const ColdHeliumOptions&);
// Solid weight including the core and optional dense-transition joins, followed
// by derivatives in ln T, ln rho, XH, X3 and Z. Zero when the phase is off.
std::array<double,6> cold_helium_solid_response(double T,double rho,const Composition&,
    const ColdHeliumOptions& = {});
// Electron components for independent checks: 0 ideal, 1 exchange-correlation.
HelmholtzJet cold_helium_component_jet(int,double T,double rho,const Composition&,const ColdHeliumOptions& = {});
} // namespace ember

#pragma once
#include "ember/metal_group_transport.hpp"
#include "ember/evolution.hpp"
#include <array>
#include <functional>
#include <string>
#include <vector>

namespace ember {
// O/Ne/Fe/residual metal groups advanced between accepted evolution intervals.
// Operator split after each accepted step. The main solve still moves ONE inert metal mass per cell; this sidecar
// only redistributes that mass among groups, preserving the cell inert inventory. Group feedback changes the EOS
// and conduction; the split update records rather than injects its energy change. Per face:
//   F_k = f_k(upwind) * J_bulk + J_rel,k,  J_bulk reconstructed exactly from the main solve's inert change (closed
//   centre; inert metals are not burned), J_rel,k = J_k - f_k(face) * sum_j J_j from the group kernel (zero sum).
// Group masses are implicit (positive M-matrix: own-group Jacobian, Scharfetter-Gummel where needed, flux matched to
// the actual relative rate) for all four groups; the per-cell zero-sum mismatch is removed proportionally and recorded.
// A non-positive group is an error, not clipped.
// Mixing regions of the accepted model are homogenized. Heat: the relative fluxes dissipate
// Q = -sum_faces T sum_k J_rel,k F_k (erg/s), which the fixed-pattern EOS does not contain. It is RECORDED, not fed
// back; its ratio to L is reported so the omission is measured. With metal_group_feedback the shares DO enter the material
// (EOS correction, conduction), so the sidecar then changes the star; see the driver's restart identity.
inline constexpr std::size_t SIDECAR_GROUPS=4;   // O, Ne, Fe, residual
struct MetalGroupSidecar {
  double age{};                                            // s; must equal the model age it accompanies
  std::vector<std::array<double,SIDECAR_GROUPS>> fraction; // group share of the cell's inert metal mass
  double heat{};                                           // cumulative relative-flux dissipation, erg
  double steps{};
  double share_energy{};   // cumulative fixed-structure share-update energy jump, erg (feedback runs)
  double radiated{};       // cumulative radiated energy over the same accepted steps, erg
};
struct MetalGroupSidecarOptions {
  double minimum_temperature{3e4};
  double liquid_solid_fraction{1e-6};   // faces with a larger mean solid fraction are 'solid' faces
  // Crystallized material: baseline 0 = groups frozen (no relative flux on solid faces). A positive value is an
  // explicit, uncalibrated sensitivity: liquid-kernel relative fluxes scaled by 1-(1-solid_mobility)*w_solid.
  double solid_mobility{0};
  // Flux matching of the linearized face coefficients to the actual relative rate is accepted for ratios inside
  // [1/matching_bound, matching_bound]; otherwise fallback 0 = donor-cell advection with velocity J/face-mean content
  // (default), 1 = the unmatched positive SG/upwind coefficients (sensitivity).
  double matching_bound{100};
  int fallback{0};
  double mobility{1};                   // scenario scale on the relative fluxes
  int substeps{1};                      // relinearizations within one accepted step
  std::size_t threads{1};               // independent face evaluations; reductions retain their original order
  double minimum_inert{1e-10};          // relative group fluxes only between cells with at least this inert fraction
  // Optional turbulent (fingering/thermohaline) face mass conductance G (g/s per unit mass-fraction difference) at
  // the accepted structure, the coefficient the main solve applied to each metal component. Adds the zero-sum share
  // mixing G*(g_k,L - g_k,R) - f_k*G*(I_L - I_R); the bulk part already arrives in the reconstructed inert flux.
  std::function<double(std::size_t face)> mixing_conductance;
};
struct MetalGroupSidecarStep {
  double heat_rate{};          // erg/s, relative-flux dissipation at the lagged state
  double bulk_closure{};       // |reconstructed surface inert flux| * dt / inert inventory
  std::array<double,SIDECAR_GROUPS> inventory_change{};   // relative, each group; includes drift from per-cell normalization
  std::size_t active_faces{},solid_faces{},cold_faces{},failed_faces{},sg_faces{},drained_faces{},donor_faces{},mixing_faces{};
  double centre_O{},centre_Ne{},centre_Fe{};   // inner-cell fractions
  double relative_flux{},donor_flux{},donor_max_q{};   // g moved by |relative group flux|: all faces, donor-fallback faces, largest single donor face
  double max_normalization{};   // largest |I/sum(g) - 1| removed per cell (zero-sum linearization mismatch)
};
// Inert groups for the face kernel (O, Ne, Fe, residual of GS98) and the initial pattern shares.
std::vector<std::vector<MetalGroupSpecies>> sidecar_inert_groups();
std::array<double,SIDECAR_GROUPS> sidecar_pattern_fractions();
MetalGroupSidecar pattern_sidecar(const Model&);
MetalGroupSidecarStep advance_metal_group_sidecar(MetalGroupSidecar&,const Model& before,const Model& after,
    const MetalGroupFaces&,const MixingRegions&,const std::function<double(double,double,const Composition&)>& solid_fraction,
    const MetalGroupSidecarOptions& = {});
void write_metal_group_sidecar(const std::string& checkpoint,const MetalGroupSidecar&);
bool read_metal_group_sidecar(const std::string& checkpoint,double age,std::size_t cells,MetalGroupSidecar&);
} // namespace ember

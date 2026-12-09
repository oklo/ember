#pragma once
#include "ember/metal_cn_transport.hpp"
#include "ember/collision_transport.hpp"
#include "ember/metal_group_potential.hpp"
#include "ember/cold_helium_base.hpp"
#include "ember/model.hpp"
#include <functional>
#include <span>
#include <vector>

namespace ember {
class VariableMetalHelmholtzEos;
// Independent metal-group state for implicit composition transport.
// Physical independent masses per cell: H1, He3, C12, C13, N14, up to six inert metal groups, initial D.
// He4 is one minus their sum; the CN ledger is the C12/C13/N14 entries; total Z = C12+C13+N14+sum(inert).
inline constexpr std::size_t GROUP_N=12,GROUP_D=11,GROUP_INERT=5,GROUP_MAX_INERT=6;
using GroupVector=std::array<double,GROUP_N>;
using GroupMatrix=std::array<GroupVector,GROUP_N>;
struct GroupFaceResponse {GroupVector rate{};GroupMatrix dleft{},dright{};};
using GroupFlux=std::function<GroupFaceResponse(std::size_t face,const Composition& left,const Composition& right,
    const GroupVector& left_state,const GroupVector& right_state,bool derivatives)>;
struct MetalGroupTransportResult {
  std::vector<Composition> composition;std::vector<GroupVector> states;
  std::vector<std::pair<std::size_t,GroupVector>> boundary_fluxes;
  GroupVector integrated_balance{};double residual{},abundance_correction{};std::size_t iterations{};
};
// Split a ledger composition's inert metal mass into groups with the given mass fractions (summing to one).
GroupVector group_state(const Composition&,std::span<const double> inert_fractions);
// Material composition (fixed-pattern EOS lookup plus actual CN ledger) of a group state; consistency is checked.
Composition group_composition(const Composition& pattern_reference,const GroupVector&);
// Throws unless the composition and the group state describe the same inventory (ledger, Z, H, He3, D, signs).
void check_group_state(const Composition&,const GroupVector&,std::size_t inert_groups);
// The production implicit step (same template, conservation, Newton, line search) with group state.
MetalGroupTransportResult burn_metal_groups_and_diffuse(const Model& thermal,const Model& previous,
    std::span<const GroupVector> previous_states,const PPCNNetwork&,const MixingRegions&,const GroupFlux&,double dt,
    const SpeciesTransportOptions& = {},std::span<const double> common_mixing_rates = {},
    std::span<const GroupVector> initial_guess = {});
// Common-group compatibility mode: one metal velocity (production face) advects every CN isotope and inert group
// donor-cell, exactly as common_metal_cn_flux does for the single inert mass.
GroupFaceResponse common_group_flux(const MetalSpeciesFaceResponse&,const GroupVector& left,const GroupVector& right,
    bool derivatives);
// Independent groups: C12, C13, N14 and each inert group are separate velocity coordinates of the screened kernel.
struct MetalGroupFaceOptions {
  std::vector<std::vector<MetalGroupSpecies>> inert;   // internal species of each inert group (weights sum to one)
  std::size_t first_trace_inert{static_cast<std::size_t>(-1)};   // inert groups at/after this index may use direct moments
  std::vector<double> direct_log10_strength;std::vector<std::array<double,4>> direct_log_moments;
  bool potential_correction{true};          // add the group free-energy correction (domain-checked)
  ColdHeliumOptions correction_domain{};    // production dense-core domain required for the correction
  MetalGroupPotentialOptions potential{};   // same liquid as the selected EOS (e.g. continuation coupling)
  double minimum_temperature{0};
  double finite_difference{1e-6};           // relative step for the optional finite-difference face Jacobian
  bool finite_difference_jacobian{false};   // default: analytic chain rule (potential Hessians + Differential kernel)
  // P1342: electron density/stiffness and ionic screening from the actual group mixture (equivalent-density electron
  // gas; group charge moments and number densities). false reproduces the fixed-GS98-pattern face inputs.
  bool group_screening{true};
  // Optional solid-phase scenario (as production use_phase_mobility): rates scale by 1-(1-solid_mobility)*w_solid at the
  // face-mean state. The factor multiplies the Jacobian blocks as a constant (its own derivative is omitted; the residual
  // is exact). Default: off.
  std::function<std::array<double,6>(double,double,const Composition&)> solid_response;
  double solid_mobility{1};
};
class MetalGroupFaces {
 public:
  MetalGroupFaces(const VariableMetalHelmholtzEos&,const ScreenedCollisionTransport&,MetalGroupFaceOptions);
  GroupFaceResponse eval(double mlo,double mhi,const Point& lo,const Composition& a,const GroupVector& va,
      const Point& hi,const Composition& b,const GroupVector& vb,bool derivatives) const;
  // Diagnostics of the last evaluation are not stored (thread safe); value-only rates:
  GroupVector rates(double mlo,double mhi,const Point& lo,const Composition& a,const GroupVector& va,
      const Point& hi,const Composition& b,const GroupVector& vb,double* dissipation=nullptr,GroupVector* by_species=nullptr,
      GroupVector* forces=nullptr) const;   // forces: per-species thermodynamic force (same index as rates)
  // dissipation (erg/s) = -T_face * sum_k rate_k * force_k >= 0: heat released by the face's diffusive fluxes.
 private:
  GroupFaceResponse analytic(double mlo,double mhi,const Point& lo,const Composition& a,const GroupVector& va,
      const Point& hi,const Composition& b,const GroupVector& vb) const;
  const VariableMetalHelmholtzEos& eos_;const ScreenedCollisionTransport& collisions_;MetalGroupFaceOptions o_;
};
} // namespace ember

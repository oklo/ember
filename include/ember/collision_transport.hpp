#pragma once
#include "ember/material_transport.hpp"
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <vector>
#include <array>

namespace ember {
template<std::size_t Species> struct BasicCollisionTransportResponse {
  // Response to (-chemical_acceleration/T, -energy_scale grad(T)/T^2).
  // Last flux is reduced heat / energy_scale; EOS enthalpy is not included.
  std::array<std::array<double,Species+1>,Species+1> mobility{};
  std::array<double,Species> transport_enthalpy{};
  std::array<bool,Species> active_species{};
  double conductivity{}, energy_scale{}, eta{}, electron_density{}, b_thermal{};
  double maximum_solve_backward_error{};
};
template<std::size_t Species> struct BasicCollisionTransportPartial {
  std::array<std::array<double,Species+1>,Species+1> mobility{};
  std::array<double,Species> transport_enthalpy{};
  double conductivity{},energy_scale{},eta{},electron_density{},b_thermal{};
};
template<std::size_t Species> struct BasicCollisionTransportDerivatives {
  BasicCollisionTransportResponse<Species> value;
  // Coordinates: ln T, ln rho, X, Y3, Z, ln screening_length.
  std::array<BasicCollisionTransportPartial<Species>,6> partials{};
  // An absent species stays removed. Its composition derivative is undefined
  // at the boundary; callers must not use the zero storage as a derivative.
  std::array<bool,6> defined{};
};
// Diagnostic grouping of the GS98 metals into independently moving groups (not used by evolution).
// groups partition the gs98_metals indices; each trace entry {mass fraction, mass number, charge} is its own
// group and takes its mass from group trace_from (pattern-weighted), so total Z is preserved.
struct MetalGroupSpec {
  std::vector<std::vector<std::size_t>> groups;
  std::vector<std::array<double,3>> trace;
  std::size_t trace_from{};
  // Optional direct source moments beyond the table for trace pairs: ln of the four collision moments on an
  // increasing log10(strength) grid (linear interpolation). A pair beyond both the table and this grid is refused
  // unless omit_missing_trace_drag is set; that diagnostic mode drops required positive drag and is never a default.
  std::vector<double> direct_log10_strength;
  std::vector<std::array<double,4>> direct_log_moments;
  bool omit_missing_trace_drag{false};
};
// General definition: each group has fixed internal species (mass number, charge, mass weight; weights sum to one).
// Groups at index >= first_trace may use the direct moments beyond the table.
struct MetalGroupSpecies {double mass_number{},charge{},weight{};};
struct MetalGroupDefinition {
  std::vector<std::vector<MetalGroupSpecies>> groups;
  std::size_t first_trace{static_cast<std::size_t>(-1)};
  // Calibration only: >= 0 selects a single barycentric trace coordinate for that group (all other ions compensate).
  std::ptrdiff_t barycentric_group{-1};
  std::vector<double> direct_log10_strength;
  std::vector<std::array<double,4>> direct_log_moments;
  // Diagnostic only: drop trace pairs beyond the table and the direct grid (counted in omitted_trace_pairs).
  // Production use must leave this false; a missing required drag pair then throws.
  bool omit_missing_trace_drag{false};
};
MetalGroupDefinition metal_group_definition(const MetalGroupSpec&,double Z,std::vector<double>& group_fractions);
// Coordinates: light species (H, He3 when present; count 'light'), then groups, then heat.
struct MetalGroupResponse {
  std::vector<std::vector<double>> mobility;
  std::vector<double> transport_enthalpy,group_fraction;
  std::size_t light{};
  int omitted_trace_pairs{},direct_trace_pairs{};
  double maximum_trace_log10_strength{};
  double conductivity{},energy_scale{},maximum_solve_backward_error{};
};
struct MetalGroupPartial {std::vector<std::vector<double>> mobility;std::vector<double> transport_enthalpy;double conductivity{},energy_scale{};};
// Partials with respect to ln T, ln rho, X, Y3, Z_1..Z_G, ln screening length.
struct MetalGroupDerivatives {MetalGroupResponse value;std::vector<MetalGroupPartial> partials;};
using CollisionTransportResponse=BasicCollisionTransportResponse<2>;
using CollisionTransportPartial=BasicCollisionTransportPartial<2>;
using CollisionTransportDerivatives=BasicCollisionTransportDerivatives<2>;
using BulkMetalCollisionResponse=BasicCollisionTransportResponse<3>;
using BulkMetalCollisionDerivatives=BasicCollisionTransportDerivatives<3>;
struct CollisionScreeningDerivatives {
  double value{};
  // Coordinates: ln T, ln rho, X, Y3, Z, ln electron_stiffness.
  std::array<double,6> partials{};
  std::array<bool,6> defined{};
};

// Conditional kinetic model: classical repulsive screened ion collisions,
// nonrelativistic Born/Pauli electrons, ten electron energy modes, ion heat
// variables and leading Brownian ion heat relaxation. Metals are fully
// stripped, stationary GS98 carriers. Input fractions are baryonic.
// This is not an ionization or screening prescription for a cool atmosphere.
class ScreenedCollisionTransport {
 public:
  enum class ElectronPairs { tabulated, degenerate_limit };
  explicit ScreenedCollisionTransport(const std::string& exported_table,
      ElectronPairs = ElectronPairs::tabulated);
  CollisionTransportResponse eval(double temperature, double density,
      double X, double Y3, double Z, double screening_length_cm) const;
  CollisionTransportDerivatives derivatives(double temperature,double density,
      double X,double Y3,double Z,double screening_length_cm) const;
  // Additional mass direction: all GS98 metals move at one shared velocity.
  // He4 and electron velocities enforce zero mass flow and electric current.
  // Metal heat variables and collision charges remain distinct. This is an
  // explicit grouping approximation, not independently settling elements.
  BulkMetalCollisionResponse bulk_metal_eval(double temperature,double density,
      double X,double Y3,double Z,double screening_length_cm) const;
  BulkMetalCollisionDerivatives bulk_metal_derivatives(double temperature,double density,
      double X,double Y3,double Z,double screening_length_cm) const;
  MetalGroupResponse metal_group_eval(double temperature,double density,double X,double Y3,double Z,
      double screening_length_cm,const MetalGroupSpec&) const;
  MetalGroupResponse metal_groups_eval(double temperature,double density,double X,double Y3,
      const std::vector<double>& group_fractions,double screening_length_cm,const MetalGroupDefinition&) const;
  MetalGroupDerivatives metal_groups_derivatives(double temperature,double density,double X,double Y3,
      const std::vector<double>& group_fractions,double screening_length_cm,const MetalGroupDefinition&) const;
  // Optional explicit effective static-screening calculation. The supplied
  // electron stiffness is (dP_e/dln n_e)/n_e at fixed T. No EOS is inferred.
  static double screening_length(double temperature, double density,
      double X, double Y3, double Z, double electron_stiffness_erg,
      bool include_ions);
  static CollisionScreeningDerivatives screening_derivatives(double temperature,double density,
      double X,double Y3,double Z,double electron_stiffness_erg,bool include_ions);
  // Static screening for an explicit metal-group mixture (P1342): H, He3, He4 and each group's internal species, with
  // number densities and charges from the actual group fractions (He4 compensates). Same conventions as the pattern
  // form (integer mass numbers, rho/m_u), so groups equal to the GS98 pattern reproduce screening_length.
  // electron_density() gives the actual n_e. Partials: d ln(length)/d(state variable) at fixed electron stiffness, in the
  // order X, Y3, groups; ln_stiffness is d ln(length)/d ln(stiffness).
  struct GroupScreening {double length{},electron_density{},ln_stiffness{};std::vector<double> partials;std::vector<double> dne;};
  static GroupScreening group_screening(double temperature,double density,double X,double Y3,
      const std::vector<double>& group_fractions,const MetalGroupDefinition&,double electron_stiffness_erg,bool include_ions);
  // Actual electron density of the group mixture with the same conventions (no stiffness needed).
  static double group_electron_density(double density,double X,double Y3,const std::vector<double>& group_fractions,
      const MetalGroupDefinition&);
 private:
  friend class CollisionTaylorCache;
  void check_domain(double temperature,double density,double X,double Y3,double Z,double length) const;
  struct Data;
  std::shared_ptr<const Data> data_;
};

// Per-face first-order reuse of the bulk-metal collision response within a
// radius of its last exact evaluation. Coordinates as in the partials:
// ln T, ln rho, X, Y3, Z and ln screening_length; the radius bounds every
// coordinate change (absolute for mass fractions). The returned value is
// v0 + sum_k dv/dx_k (x_k - x0_k); returned partials are those at x0. The
// truncation error is second order in the radius. A request outside the
// radius, or along an undefined direction, re-anchors with an exact solve.
// Fractional changes of each population (including reference helium) are
// also limited to 1%. Every query retains the original table-domain checks;
// a changed table or active species set always requires a new exact response.
// Each face is guarded separately; concurrent faces do not contend.
class CollisionTaylorCache {
 public:
  explicit CollisionTaylorCache(double radius,std::size_t faces=8192,bool verify=false);
  ~CollisionTaylorCache();
  BulkMetalCollisionDerivatives derivatives(const ScreenedCollisionTransport&,std::size_t face,
      double temperature,double density,double X,double Y3,double Z,double screening_length_cm) const;
  BulkMetalCollisionResponse value(const ScreenedCollisionTransport&,std::size_t face,
      double temperature,double density,double X,double Y3,double Z,double screening_length_cm) const;
  double radius() const {return radius_;}
  struct Statistics {std::size_t hits{},misses{},verified{};double worst_relative_error{};};
  Statistics statistics() const;
 private:
  struct Slot;
  BulkMetalCollisionDerivatives lookup(const ScreenedCollisionTransport&,std::size_t,
      const std::array<double,6>&,double,double,double,double,double,double) const;
  double radius_;
  std::size_t faces_;
  bool verify_;
  std::unique_ptr<Slot[]> slots_;
  mutable std::atomic<std::size_t> hits_{0},misses_{0},verified_{0};
  mutable std::mutex worst_mutex_;
  mutable double worst_{0};
};
} // namespace ember

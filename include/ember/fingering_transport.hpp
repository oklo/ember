#pragma once
#include "ember/metal_microscopic_transport.hpp"
#include "ember/fingering.hpp"
#include "ember/opacity.hpp"
#include <atomic>
#include "ember/viscosity.hpp"

namespace ember {
// Brown saturation extended to two composition fields, with the same sensible heat and
// composition mixing in every face evaluation. Native microscopic species
// fluxes remain separate; add_mixing_flux transports each actual CN isotope.
// The coefficient model currently supports fully ionized, degenerate liquid
// H/He with negligible metals. It is not an atmosphere or solid mixing law.
class BrownFingeringTransport final:public MetalMicroscopicTransport {
 public:
  BrownFingeringTransport(const MaterialEos&,const Opacity& radiation,
      const MetalMicroscopicTransport& base,const ScreenedCollisionTransport&,
      OscillatoryMixing oscillatory=OscillatoryMixing::reject);
  // Supply the selected EOS phase weight. No liquid fingering crosses a
  // face with a solid-preferred endpoint (weight >= 1/2). A soft-min weight
  // is not a liquid pore volume: it does not scale a fluid mixing law.
  // Microscopic transport and conduction still come from base unchanged.
  using SolidWeight=std::function<double(double,double,const Composition&)>;
  void exclude_solid(SolidWeight);
  // Optional model choice beyond the one-component viscosity fit (Gamma<=175, below
  // its pole near 258): evaluate a strongly coupled liquid component at the Gamma=175
  // edge (temperature raised to T*Gamma/174.9 for viscosity only). This is not a
  // one-sided bound for the mixture. The scale multiplies both viscosity terms.
  struct Viscosity {bool hold_strong_coupling{};double scale{1};};
  void select_viscosity(Viscosity);
  // Optional neglect of fluid mixing when both endpoints contain at most
  // this total non-H fraction. Stored species and microscopic fluxes remain.
  void select_trace_abundance_limit(double);
  // Optional warm closure (explicit model choice, off by default). Where a Ledoux-stable face with an inverse
  // composition gradient (B<0, grad<grad_ad+B) lies outside the cold degenerate H/He domain above, but in fully
  // ionized liquid (T above the same ionization floor), use the Kippenhahn et al. (1980) scalar thermohaline
  // diffusion D = 1.5 alpha K (-B)/(grad_ad-grad), K = (radiative + conductive) conductivity/(rho c_p), as the
  // secular closure in mixing.cpp (literature coefficient C_t = 1.5 alpha). D mixes every stored species
  // (H, He3, each CN isotope, inert metal, D) with one scalar, vanishes continuously at B=0, carries no heat and
  // uses no viscosity. Outside this domain unsupported faces are still refused.
  // At Ledoux neutrality the marginal rate is retained on subadiabatic
  // convective faces; finite MLT mixing adds its separate conductance.
  void select_warm_thermohaline(double alpha);
  // Optional fixed metal proportions in the mixing coefficients. Stored
  // groups, microscopic fluxes and structure retain their actual abundances.
  // Assessed for the warm stellar regime; full composition is the default.
  void select_pattern_metal_mixture(bool on) {pattern_metals_=on;invalidate_jacobians();}
  std::size_t held_viscosity_evaluations() const {return held_.load(std::memory_order_relaxed);}
  double maximum_held_gamma() const {return held_gamma_.load(std::memory_order_relaxed);}
  struct Face {
    double heat_luminosity{},mass_conductance{},diffusivity{};
    MetalSpeciesMatrix mixing_conductance{};
    double density_ratio{},prandtl{},diffusivity_ratio{},thermal_nusselt_excess{};
  };
  enum class Jacobian { full, frozen_coefficients };
  // Freeze the mixing tensor only in the species Jacobian. Each residual
  // reevaluates the full physical flux, so the converged equations are unchanged.
  void select_jacobian(Jacobian choice) {jacobian_=choice;invalidate_jacobians();}
  // Optional first-order closure: each interval holds the fingering conductance and heat of its
  // start model (lag_mixing), like the finite_lagged convective partition. This removes the on/off
  // coefficient discontinuity at Ledoux and density-ratio limits from the species Newton solve.
  void select_lagged(bool on) {lagged_on_=on;lagged_.clear();}
  void lag_mixing(const Model&) const override;
  // Optional (0 = off): reuse a face's central-difference coefficient derivatives while both endpoint states and
  // masses are identical and every abundance (including dependent He4) is within `relative` of the values at which
  // they were formed: a lagged Jacobian within one frozen-structure species solve. Residuals always use the current
  // physical flux, so the converged equations are unchanged. `faces` sizes the per-face store.
  // Call configuration setters only while no face evaluations are in flight.
  // Material providers must remain unchanged; explicitly invalidate if changed.
  void select_jacobian_reuse(double relative,std::size_t faces);
  void invalidate_jacobians() {invalidate_derivative_reuse();}
  void invalidate_derivative_reuse() const override {for(auto& slot:slots_)slot.valid=false;}
  std::size_t jacobian_reuse_hits() const {return reuse_hits_.load();}
  std::size_t jacobian_reuse_formed() const {return reuse_formed_.load();}
  Face face(std::size_t,double,double,const Point&,const Composition&,
            const Point&,const Composition&) const;
  MetalMicroscopicFaceResponse metal_eval(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const override;
  MetalSpeciesFaceResponse species(std::size_t i,double ml,double mh,const Point& lo,
      const Composition& a,const Point& hi,const Composition& b,bool derivatives) const override {
    return base_.species(i,ml,mh,lo,a,hi,b,derivatives);
  }
  MicroscopicHeatResponse heat(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const override;
  MicroscopicHeatResponse heat_with_total_metal_rate(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,const MetalSpeciesVector&,bool) const override;
  void add_mixing_flux(MetalCNFaceResponse&,std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const override;
  bool requires_positive_species_guess() const override {return base_.requires_positive_species_guess();}
  const char* name() const override {return "microscopic transport with Brown fingering heat and mixing";}
 private:
  void add_heat(MicroscopicHeatResponse&,std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const;
  const MaterialEos& eos_;
  const Opacity& radiation_;
  const MetalMicroscopicTransport& base_;
  const ScreenedCollisionTransport& collisions_;
  OscillatoryMixing oscillatory_;
  SolidWeight solid_weight_;
  Jacobian jacobian_{Jacobian::full};
  struct JacobianSlot {bool valid{};double ml{},mh{};Point lo{},hi{};Composition left{},right{};MetalCNMatrix dl{},dr{};};
  double reuse_relative_{};
  bool lagged_on_{false};
  mutable std::vector<Face> lagged_;
  mutable std::vector<JacobianSlot> slots_;   // one per face; a face is evaluated by one thread at a time
  mutable std::atomic<std::size_t> reuse_hits_{0},reuse_formed_{0};
  Viscosity viscosity_;
  double trace_abundance_limit_{};
  double warm_alpha_{};
  bool pattern_metals_{};
  mutable std::atomic<std::size_t> held_{0};
  mutable std::atomic<double> held_gamma_{0};
  LiquidViscosityResponse viscosity(double T,double rho,double Z,double A) const;
};
} // namespace ember

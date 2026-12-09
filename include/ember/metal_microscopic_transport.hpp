#pragma once
#include "ember/collision_transport.hpp"
#include "ember/eos_material.hpp"
#include "ember/cold_helium_base.hpp"
#include "ember/metal_cn_transport.hpp"
#include "ember/microscopic_transport.hpp"
#include <functional>

namespace ember {
struct MetalMicroscopicFaceResponse : MicroscopicHeatResponse {
  MetalSpeciesFaceResponse species;
};
// An explicit three-mass capability. Calling the two-mass interface rejects
// rather than silently dropping the metal flux or its transported enthalpy.
class MetalMicroscopicTransport : public MicroscopicTransport {
 public:
  virtual MetalMicroscopicFaceResponse metal_eval(std::size_t,double,double,
      const Point&,const Composition&,const Point&,const Composition&,bool) const=0;
  // Composition Newton steps need fluxes, not derivatives of unused heat.
  // Providers with costly heat responses can override this exact shortcut.
  virtual MetalSpeciesFaceResponse species(std::size_t face,double ml,double mh,
      const Point& lo,const Composition& a,const Point& hi,const Composition& b,bool derivatives) const {
    return metal_eval(face,ml,mh,lo,a,hi,b,derivatives).species;
  }
  virtual MicroscopicHeatResponse heat_with_total_metal_rate(std::size_t,double,double,
      const Point&,const Composition&,const Point&,const Composition&,
      const MetalSpeciesVector&,bool) const=0;
  // Optional nonlinear macroscopic mixing of the actual H/He/CN inventories.
  // The face flux is shared with opposite signs by neighbouring cells. Heat
  // from these species rates is handled by heat_with_total_metal_rate.
  virtual void add_mixing_flux(MetalCNFaceResponse&,std::size_t,double,double,
      const Point&,const Composition&,const Point&,const Composition&,bool) const {}
  MicroscopicFaceResponse eval(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const final;
  MicroscopicHeatResponse heat(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const override;
  bool uses_total_species_heat() const final {return true;}
};

MetalMicroscopicFaceResponse metal_microscopic_face(const MetalMicroscopicTransport&,
    std::size_t,double,double,const Point&,const Composition&,const Point&,const Composition&,bool);
MetalSpeciesFaceResponse metal_species_face(const MetalMicroscopicTransport&,
    std::size_t,double,double,const Point&,const Composition&,const Point&,const Composition&,bool);
MicroscopicHeatResponse microscopic_heat_with_total_metal_rate(const MetalMicroscopicTransport&,
    std::size_t,double,double,const Point&,const Composition&,const Point&,const Composition&,
    const MetalSpeciesVector&,bool);

// Conditional fully stripped transport. All GS98 metals share one mass
// velocity, while their collision charges and heat variables remain distinct.
// The temperature bound limits evaluation; it does not prove full ionization.
class ScreenedMetalMicroscopicTransport final : public MetalMicroscopicTransport {
 public:
  ScreenedMetalMicroscopicTransport(const MaterialEos&,
      ScreenedCollisionTransport,bool include_ion_screening,double minimum_temperature,
      std::array<bool,3> active_species={true,true,true},bool radiation_with_redistribution=false);
  MetalMicroscopicFaceResponse metal_eval(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const override;
  MicroscopicHeatResponse heat(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,bool) const override;
  MicroscopicHeatResponse heat_with_total_metal_rate(std::size_t,double,double,const Point&,
      const Composition&,const Point&,const Composition&,const MetalSpeciesVector&,bool) const override;
  const char* name() const override {return "conditional fully stripped H/He/metal species and heat transport";}
  bool requires_positive_species_guess() const override {return true;}
  // Optional per-face first-order reuse of collision responses (see
  // CollisionTaylorCache). Null restores exact evaluation at every call.
  void use_collision_taylor(std::shared_ptr<const CollisionTaylorCache> cache) {taylor_=std::move(cache);}
  // Optional first-order reuse of the EOS composition potential (per mesh
  // point) and exchange/radiation enthalpies (per face) within radius r of an
  // exact anchor in ln T and ln rho (absolute) and XH, X3, Z (relative to
  // the anchor's fraction), using the EOS's own first
  // derivatives. Returned derivative arrays are the anchor's. r=0 disables.
  void use_eos_taylor(double radius,bool verify=false);
  // Optional phase scenario: multiply the entire species mobility matrix by
  // (1-w)+remaining*w, where w is the selected EOS solid weight. The same
  // factor applies to microscopic carried heat; zero-flux conduction remains.
  // remaining=0 is an immobile-solid limit, not a calibrated crystal law.
  void use_phase_mobility(const ColdHeliumOptions&,double remaining);
  // Sensitivity factor on species mobility and its carried heat. Equilibrium
  // chemical potentials and zero-species-flow conductivity are unchanged.
  void use_species_mobility_scale(double factor);
  // Optional classical-mobility approximation for dense, cold H/He with
  // Z <= 1e-8 and no deuterium. The EOS and collision domains still apply.
  // minimum_T=0 disables; otherwise T >= 15000 K and rho >= 600 g/cm3.
  // Configure before evaluating faces. Settings belong to this provider.
  void use_cold_domain(double minimum_T,double minimum_rho=600);
  // Optional omission of microscopic drift for negligible metals only.
  // Both endpoints must have Z below the cutoff, rho >=600 and 10--30 kK.
  // Abundances, nuclear reactions and macroscopic transported heat remain.
  void use_cold_trace_metal_cutoff(double cutoff);
  // Optional omission in the cold hydrogen envelope: both XH > .99,
  // T < 300 kK, and Z below cutoff (at most 1e-8). Retain metal inventories
  // and macroscopic mixing; the EOS/collision domain checks still apply.
  void use_envelope_trace_metal_cutoff(double cutoff);
  // Fit the metal flux to ideal diffusion plus excess chemical-potential
  // drift. Other rows retain their original flux. Default: arithmetic mean.
  void use_exponential_metal_flux(bool enabled) {exponential_metal_flux_=enabled;}
  // A different phase EOS supplies its own solid fraction and derivatives in
  // ln T, ln rho, XH, X3 and Z, keeping transport tied to that same phase state.
  using SolidResponse=std::function<std::array<double,6>(double,double,const Composition&)>;
  // Abundance (1-X) below which pure-H faces stop microscopic exchange; 0 keeps the original law.
  static double trace_exchange_cutoff;
  void use_phase_mobility(SolidResponse,double remaining);
  struct EosReuse {std::size_t hits{},exact{},verified{};double worst_potential{},worst_enthalpy{};};
  EosReuse eos_reuse_statistics() const;
 private:
  const MaterialEos& eos_;
  ScreenedCollisionTransport collisions_;
  bool include_ions_;
  double minimum_temperature_;
  std::array<bool,3> active_;
  double cold_trace_metal_cutoff_{};
  double envelope_trace_metal_cutoff_{};
  bool exponential_metal_flux_{};
  bool radiation_with_redistribution_;
  std::shared_ptr<const CollisionTaylorCache> taylor_;
 public:
  struct EosCache;
 private:
  std::shared_ptr<EosCache> eos_cache_;
  SolidResponse solid_response_;
  double solid_mobility_=1,species_mobility_scale_=1;
  double cold_minimum_temperature_=0,cold_minimum_density_=600;
};
} // namespace ember

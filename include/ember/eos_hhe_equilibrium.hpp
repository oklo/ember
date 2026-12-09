#pragma once
#include "ember/eos_material.hpp"
#include "ember/cold_helium_base.hpp"
#include <memory>

namespace ember {
// Select liquid, solid or liquid/solid coexistence in dense, low-metal H/He.
// Both references must share the same warm EOS and energy/entropy matching;
// liquid must omit the old same-composition phase term. Outside the assessed
// transition, use the original EOS. The references must outlive this object.
// The quantum H/He phase model remains an explicitly approximate option.
class HHeEquilibriumEos final : public MaterialEos {
 public:
  HHeEquilibriumEos(const MaterialEos& original,const MaterialEos& liquid,
                    const ColdHeliumOptions&);
  ~HHeEquilibriumEos();
  const char* name() const override {return "H/He phase equilibrium";}
  std::array<HelmholtzJet,10> material_jets(double,double,const Composition&,
                                         std::size_t channels) const override;
  // Selected solid fraction and derivatives in ln T, ln rho, XH, He3, Z.
  std::array<double,6> solid_response(double,double,const Composition&) const;
  double solid_fraction(double T,double rho,const Composition& c) const override {
    return solid_response(T,rho,c)[0];
  }
  void validate_composition_domain(double,double,const Composition&) const override;
  std::optional<DensityRange> density_range(double,const Composition&) const override;
  std::optional<DensityRange> density_range_near(double,const Composition&,double) const override;
 private:
  struct Implementation;
  std::unique_ptr<Implementation> impl_;
};
} // namespace ember

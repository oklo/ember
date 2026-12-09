#include "ember/cold_helium_base.hpp"
#include "ember/eos_material.hpp"
#include "ember/metal_group_potential.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
class CoreMaterial : public ember::MaterialEos {
  ember::ColdHeliumOptions options;
 public:
  CoreMaterial() {
    options.enriched_core=true;options.separated_core_phase=true;
    options.mixture_phase=true;options.liquid_continuation_gamma=200;
    options=ember::enriched_core_options(options);
  }
  const char* name() const override {return "separated core pressure benchmark";}
  void validate_composition_domain(double T,double rho,const ember::Composition& c) const override {
    ember::cold_helium_validate(T,rho,c,options);
  }
  std::optional<DensityRange> density_range(double,const ember::Composition&) const override {return DensityRange{2e4,6e4};}
  std::array<ember::HelmholtzJet,10> material_jets(double T,double rho,const ember::Composition& c,std::size_t n) const override {
    auto f=ember::cold_helium_material_jets(T,rho,c,n,options);
    ember::MetalGroupPotentialOptions p;p.liquid_continuation_gamma=200;
    const auto d=ember::inert_group_eos_correction(T,rho,c,n,p);
    for(std::size_t k=0;k<n;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<4;++j)f[k][i][j]+=d[k][i][j];
    return f;
  }
};
int main() try {
  CoreMaterial eos;ember::Composition c;
  c.basis=ember::AbundanceBasis::baryon_mass;c.metal_inventory=ember::MetalInventory::gs98;
  c.cn_mass_convention=ember::CNMassConvention::explicit_metal_mass;
  c.X={3.1605623488337467e-7,8.731100757555232e-13,0.5267446290615284,0.0953072048396735,0.0010708674701086903,0.02634779023903103,0.21801777696576954,0.1325114153667809,0};
  c.cn_molality=std::array<double,3>{9.92791972088382e-6,2.8593889647027696e-6,0.008229927842371207};
  c.inert_group_shares=std::array<double,4>{0.4125264662949872,0.10506944154243407,0.29787979639719364,0.1845242957653851};
  double worst=0;
  for(double dt:{-1e-5,0.,1e-5})for(double dr:{-1e-6,0.,1e-6})for(double guess:{.999,1.001}) {
    const double T=135272.1690240176*std::exp(dt),rho=52630.60850068188*std::exp(dr);
    const double P=eos.eval(T,rho,c).P;
    const double found=eos.rho_from_PT(T,P,c,guess*rho);
    worst=std::max(worst,std::abs(found/rho-1));
  }
  std::printf("Density inversion through helium freezing: maximum relative error %.3g\n",worst);
  return worst<1e-10?0:1;
} catch(const std::exception& e) {
  std::fprintf(stderr,"Pressure inversion failed: %s\n",e.what());return 1;
}

// The bulk species solve must retain the local metal proportions advanced
// by the separate group update, including at a mixed-region boundary.
#include "ember/metal_cn_transport.hpp"
#include "ember/constants.hpp"
#include <iostream>
using namespace ember;

int main() {
  Model model;
  model.M = .1 * constants::Msun;
  model.luminosity_grid = LuminosityGrid::volume_faces;
  const std::array<std::array<double, 4>, 3> shares{{
      {.5, .1, .2, .2}, {.3, .2, .3, .2}, {.1, .2, .4, .3}}};
  for (int i = 0; i < 3; ++i) {
    model.m.push_back(model.M * (i == 2 ? 1. : .1 + .4 * i));
    model.y.push_back({std::log(1e9 * (1 + i)), std::log(100.), std::log(1e6), 1e30});
    auto c = solar_scaled(.5, .02);
    c.basis = AbundanceBasis::baryon_mass;
    c.metal_inventory = MetalInventory::gs98;
    c.X[1] = .001;
    c.X[2] -= .001;
    c.cn_molality = initial_gs98_cn(c);
    c = explicit_cn_material(c);
    c.inert_group_shares = shares[i];
    model.comp.push_back(c);
  }
  PPCNNetwork nuclear;
  bool faces_retained = true;
  const MetalCNFlux zero_flux = [&](std::size_t face, const Composition& left,
                                    const Composition& right, bool) {
    faces_retained &= left.inert_group_shares == model.comp[face].inert_group_shares
        && right.inert_group_shares == model.comp[face + 1].inert_group_shares;
    return MetalCNFaceResponse{};
  };
  int failures = 0;
  // The grouped case also exercises a face whose left cell is not the first
  // member of its convective region. Group proportions stay frozen during
  // this solve; their conservative mixing follows in the group update.
  for (const auto& regions : {MixingRegions{{0, 1}, {1, 2}, {2, 3}},
                              MixingRegions{{0, 2}, {2, 3}}}) {
    faces_retained = true;
    const auto result = burn_metal_cn_and_diffuse(
        model, model, nuclear, regions, zero_flux, 1., {});
    for (std::size_t i = 0; i < model.size(); ++i) {
      const bool retained = result.composition[i].inert_group_shares
          == model.comp[i].inert_group_shares;
      std::cout << "regions " << regions.size() << " cell " << i
                << " retained " << retained << '\n';
      failures += !retained;
    }
    auto current=model;current.comp=result.composition;
    const auto reconstructed=reconstruct_metal_fluxes(
        current,model,nuclear,regions,result.boundary_fluxes,1.);
    for(const auto& row:reconstructed.cell_balances)
      for(double residual:row)failures+=std::abs(residual)>1e-12;
    auto changed=current.comp.front();changed.X[0]+=.001;changed.X[2]-=.001;
    failures+=changed.same_bulk_composition(current.comp.front());
    std::cout << "face proportions retained " << faces_retained << '\n';
    failures += !faces_retained;
  }
  return failures ? 1 : 0;
}

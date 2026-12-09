#include "../apps/envelope_reservoir.hpp"
#include <stdexcept>
#include <iostream>
using namespace ember;
namespace {
void check(bool ok) { if(!ok)throw std::runtime_error("pure-H reservoir check failed"); }
}
int main() {
  Composition h;h.basis=AbundanceBasis::baryon_mass;h[Species::H1]=1;
  check(driver::pure_h_reservoir(h));
  auto trace=h;trace[Species::H1]=std::nextafter(1.,0.);
  trace[Species::He4]=1-trace.h1();check(driver::pure_h_reservoir(trace));
  for(auto species:{Species::He3,Species::He4,Species::H2,Species::C12,Species::Zrest}) {
    auto c=h;c[Species::H1]-=1e-10;c[species]=1e-10;
    check(!driver::pure_h_reservoir(c));
  }
  auto bad=h;bad[Species::He3]=-1e-30;check(!driver::pure_h_reservoir(bad));
  bad=h;bad[Species::He4]=std::numeric_limits<double>::quiet_NaN();
  check(!driver::pure_h_reservoir(bad));
  bad=h;bad.cn_molality=std::array<double,3>{1e-12,0,0};
  check(!driver::pure_h_reservoir(bad));
  Model m;m.M=1e33;m.envelope_mass=1.5e-4*m.M;
  m.m={.9*m.M,.99*m.M,m.M-m.envelope_mass};m.y.resize(3);m.comp={h,trace,trace};
  check(!driver::pure_h_reservoir(m,1e-14).eligible);
  m.luminosity_grid=LuminosityGrid::volume_faces;
  auto a=driver::pure_h_reservoir(m,1e-14);
  check(a.eligible && a.cells==3 && a.trace_mass_g>0);
  check(!driver::pure_h_reservoir(m,1e-21).eligible);
  m.comp[1][Species::H1]=.99;m.comp[1][Species::He4]=.01;
  check(!driver::pure_h_reservoir(m,1e-14).eligible);
  m.comp[1]=h;m.comp[2]=h;check(driver::pure_h_reservoir(m,1e-14).eligible);
  std::cout<<"Pure-H, resolved layer, finite inventory, D/metals/CN and invalid-state controls pass\n";
}

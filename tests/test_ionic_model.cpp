#include "ember/ionic_model.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>

using namespace ember;
int main() {
  Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[0]=.12;c.X[1]=.015;c[Species::Zrest]=.02;c.X[2]=1-c.X[0]-c.X[1]-c.Z();
  int failures=0;
  auto check=[&](double a,double b,const char* label) {
    const double e=std::abs(a-b)/std::max({std::abs(a),std::abs(b),1.});
    if(!(e<2e-4)){++failures;std::cerr<<label<<" relative error "<<e<<'\n';}
  };
  // Independent differences cross both the density and degeneracy overlaps.
  for(const auto point:std::array<std::array<double,2>,5>{{
      {8e5,350.},{3e5,700.},{1e6,3000.},{2e5,10000.},{5e4,3000.}}}) {
    const auto [T,rho]=point;
    const auto j=dense_ionic_correction(T,rho,c);
    constexpr double h=2e-5;
    for(unsigned d=0;d<2;++d) {
      const auto plus=dense_ionic_correction(T*std::exp(d==0?h:0),rho*std::exp(d==1?h:0),c);
      const auto minus=dense_ionic_correction(T*std::exp(d==0?-h:0),rho*std::exp(d==1?-h:0),c);
      for(unsigned k=0;k<10;++k) {
        check((plus[k][0][0]-minus[k][0][0])/(2*h),j[k][d==0][d==1],"thermal/density derivative");
      }
      check((plus[0][1][0]-minus[0][1][0])/(2*h),j[0][1+(d==0)][d==1],"thermal curvature");
    }
    for(unsigned d=0;d<3;++d) {
      Composition plus=c,minus=c;
      const auto species=d==2?Species::Zrest:static_cast<Species>(d);
      plus[species]+=h;plus.X[2]-=h;minus[species]-=h;minus.X[2]+=h;
      const auto a=dense_ionic_correction(T,rho,plus),b=dense_ionic_correction(T,rho,minus);
      check((a[0][0][0]-b[0][0][0])/(2*h),j[d+1][0][0],"composition derivative");
      check((a[0][1][0]-b[0][1][0])/(2*h),j[d+1][1][0],"thermal/composition derivative");
    }
  }
  // Warm dilute material retains its source exactly.
  for(const auto point:std::array<std::array<double,2>,2>{{{1e6,10.},{1e8,1000.}}}) {
    const auto j=dense_ionic_correction(point[0],point[1],c);
    for(const auto& channel:j)for(const auto& row:channel)for(double v:row)
      if(v!=0){++failures;std::cerr<<"nonzero correction outside the overlap\n";}
  }
  std::cout<<"ionic replacement: "<<failures<<" failures\n";
  return failures?1:0;
}

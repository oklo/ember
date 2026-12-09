#include "ember/detail/thermal_coordinate.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
class FreezingMaterial : public ember::Eos {
 public:
  const char* name() const override {return "piecewise caloric freezing benchmark";}
  ember::EosState eval(double T,double rho,const ember::Composition&) const override {
    const double condensed=1e20*std::pow(rho/5e4,5./3),thermal=rho*1e7*T;
    ember::EosState e;e.P=condensed+thermal;e.chiT=thermal/e.P;
    e.chiRho=((5./3)*condensed+thermal)/e.P;
    e.E=1e7*T+1e12*std::clamp((T-135000)/2,0.,1.);
    e.cv=1e7+(T>135000 && T<135002?5e11:0);
    return e;
  }
};
int main() {
  FreezingMaterial eos;ember::Composition c;double worst=0;
  for(double rho:{49995.,50005.})for(double targetT:{134970.,134999.9,135000.,135000.3,135001.9,135002.,135030.})
    for(double guess:{134950.,135050.}) {
      const auto e=eos.eval(targetT,rho,c);
      const double target=e.E+e.P*(1/rho-1/50000.);
      const double answer=std::exp(ember::detail::temperature_at_thermal_energy(eos,c,rho,50000.,target,std::log(guess),100.));
      worst=std::max(worst,std::abs(answer/targetT-1));
    }
  std::printf("Known temperatures across a sharp latent-heat interval: maximum error %.3g\n",worst);
  // Opposite cell energy changes cancel only after mass weighting. The
  // common temperature offset must recover the independently chosen root
  // even when both cells cross their latent-heat interval along the way.
  for(double expected:{-.0002,0.,.0002}) {
    const std::array<double,2> T{134990.,135010.},weight{1.,3.},redistributed{9e10,-3e10};
    std::array<double,2> target{};
    for(std::size_t i=0;i<2;++i)target[i]=eos.eval(T[i]*std::exp(expected),50000.,c).E+redistributed[i];
    const double found=ember::detail::thermal_root(.001,[&](double shift) {
      double energy=0,heat=0;
      for(std::size_t i=0;i<2;++i) {
        const double temp=T[i]*std::exp(shift);const auto e=eos.eval(temp,50000.,c);
        energy+=weight[i]*(e.E-target[i]);heat+=weight[i]*e.cv*temp;
      }
      return ember::detail::ThermalResidual{energy,heat,10.};
    });
    worst=std::max(worst,std::abs(found-expected));
  }
  std::printf("Including mixed-region energy exchange: maximum error %.3g\n",worst);
  const auto quantized=[](double x) {
    return ember::detail::ThermalResidual{std::round(1000*x)-.25,1000.,.01};
  };
  const double closest=ember::detail::thermal_root(0.,quantized,nullptr,.3);
  if(std::abs(quantized(closest).energy)>.3)return 1;
  bool refused=false;
  try{(void)ember::detail::thermal_root(0.,quantized,nullptr,.2);}
  catch(const std::runtime_error&){refused=true;}
  if(!refused)return 1;
  return worst<2e-10?0:1;
}

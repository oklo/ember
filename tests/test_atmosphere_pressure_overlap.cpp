#include "ember/atmosphere_pressure_overlap.hpp"
#include <cstdio>
using namespace ember;
struct Gas final : PressureDensity {
  double rho_from_PT(double T,double P,const Composition&,double=0)const override{return P/(1e8*T);}
};
struct Source final : Atmosphere {
  double scale=1,pressure=1e8,low=0,high=1e9;
  mutable unsigned calls=0;
  AtmosphereState eval(double t,double g,const Composition&)const override {
    ++calls;if(t<low || t>high)throw std::domain_error("outside source");
    AtmosphereState s;s.T=1e5*scale*std::pow(t/2500,.8)*std::pow(g/1e5,.05);
    s.depth=1e6*scale*std::pow(t/2500,.2)*1e5/g;s.Pgas=pressure;
    const double rad=constants::a_rad*std::pow(s.T,4)/3;s.P=pressure+rad;
    s.tau=std::numeric_limits<double>::quiet_NaN();s.rho=s.P/(1e8*s.T);
    s.dlnT_dlnTeff=.8;s.dlnT_dlng=.05;
    s.dlnP_dlnTeff=4*rad/s.P*.8;s.dlnP_dlng=4*rad/s.P*.05;return s;
  }
  const char* name()const override{return "fixed-pressure test family";}
};
int main() {
  Gas gas;Source cool,warm;cool.high=2700;warm.low=2400;warm.scale=1.03;
  PressureAtmosphereOverlap overlap(gas,cool,warm,2500,2600);
  auto c=solar_scaled(.7,.02);double worst=0;int failed=0;
  for(double t:{2490.,2500.,2525.,2550.,2575.,2600.,2610.}) {
    const double g=1e5,h=1e-6;auto s=overlap.eval(t,g,c);
    for(unsigned direction=0;direction<2;++direction) {
      const auto p=overlap.eval(t*std::exp(direction==0?h:0),g*std::exp(direction==1?h:0),c);
      const auto m=overlap.eval(t*std::exp(direction==0?-h:0),g*std::exp(direction==1?-h:0),c);
      const double dt=direction==0?s.dlnT_dlnTeff:s.dlnT_dlng;
      const double dp=direction==0?s.dlnP_dlnTeff:s.dlnP_dlng;
      worst=std::max({worst,std::abs(std::log(p.T/m.T)/(2*h)-dt),
                      std::abs(std::log(p.P/m.P)/(2*h)-dp)});
    }
    auto a=cool.eval(t,g,c),b=warm.eval(t,g,c);
    if(!(s.T>=a.T*(1-1e-14) && s.T<=b.T*(1+1e-14)
        && s.depth>=a.depth*(1-1e-14) && s.depth<=b.depth*(1+1e-14)
        && s.Pgas==1e8 && std::isnan(s.tau)))++failed;
  }
  const auto before_warm=warm.calls;overlap.eval(2300,1e5,c);
  const auto before_cool=cool.calls;overlap.eval(2800,1e5,c);
  if(warm.calls!=before_warm+1 || cool.calls!=before_cool)++failed;
  warm.pressure=2e8;bool rejected=false;
  try{overlap.eval(2550,1e5,c);}catch(const std::domain_error&){rejected=true;}
  if(!rejected || worst>2e-7)++failed;
  std::printf("pressure-overlap derivative error %.4g; failures %d\n",worst,failed);
  return failed?1:0;
}

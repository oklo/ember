// Source-derived tables exercise interpolation and domain refusal.
// 1. Every table node is reproduced exactly (log T to 1e-12, depth to 1e-12 relative).
// 2. C1: derivatives are continuous across interior nodes (one-sided finite differences agree).
// 3. Returned dlnT/dlnTeff, dlnT/dlng agree with centred finite differences between nodes.
// 4. Out-of-range (Teff, g) and out-of-tolerance composition throw; there is no extrapolation.
#include "ember/atmosphere_pressure_matched.hpp"
#include "ember/composition.hpp"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
using namespace ember;
struct IdealGas final : PressureDensity {
  double rho_from_PT(double T,double P,const Composition&,double) const override {return P*2.3*1.6605e-24/(1.380649e-16*T);}
};
int main(int argc,char** argv) {
  if(argc<2){std::puts("usage: pressure_matched_check TABLE");return 2;}
  IdealGas gas;PressureMatchedAtmosphere a(gas,argv[1]);
  std::ifstream in(argv[1]);std::string line,w;std::vector<double> lte,lg,lt,dp;
  while(std::getline(in,line)) {
    std::istringstream s(line);s>>w;
    if(w=="log_teff"||w=="log_g"){std::size_t n;s>>n;auto& v=(w=="log_teff")?lte:lg;v.resize(n);for(auto& x:v)s>>x;}
    if(w=="data")break;
  }
  double t,d;while(in>>t>>d){lt.push_back(t);dp.push_back(d);}
  const Composition c=solar_scaled(.7,.02);
  int fail=0;double worst=0;
  for(std::size_t i=0;i<lte.size();++i)for(std::size_t j=0;j<lg.size();++j) {
    const auto s=a.eval(std::pow(10.,lte[i]),std::pow(10.,lg[j]),c);
    const double e1=std::abs(std::log10(s.T)-lt[i*lg.size()+j]),e2=std::abs(s.depth/dp[i*lg.size()+j]-1);
    worst=std::max({worst,e1,e2});
  }
  std::printf("node reproduction worst %.3e\n",worst);if(!(worst<1e-12))fail=1;
  // C1 across interior Teff nodes and derivative check, at a mid-gravity value
  const double g=std::pow(10.,.5*(lg[1]+lg[2]));double c1=0,fd=0;
  for(std::size_t i=1;i+1<lte.size();++i) {
    const double x=lte[i],h=1e-6;
    auto T=[&](double lx){return std::log(a.eval(std::pow(10.,lx),g,c).T);};
    const double left=(T(x)-T(x-h))/(h*std::log(10.)),right=(T(x+h)-T(x))/(h*std::log(10.));
    c1=std::max(c1,std::abs(left-right));
    const double xm=.5*(lte[i]+lte[i+1]),cd=(T(xm+h)-T(xm-h))/(2*h*std::log(10.));
    fd=std::max(fd,std::abs(cd-a.eval(std::pow(10.,xm),g,c).dlnT_dlnTeff));
  }
  std::printf("C1 jump in dlnT/dlnTeff across nodes max %.3e; returned vs FD max %.3e\n",c1,fd);
  if(!(c1<1e-4 && fd<1e-5))fail=1;
  double gravity_error=0;
  for(std::size_t j=0;j+1<lg.size();++j) {
    const double te=std::pow(10.,.5*(lte[4]+lte[5]));
    const double grav=std::pow(10.,.5*(lg[j]+lg[j+1])),h=1e-5;
    const auto s=a.eval(te,grav,c),hi=a.eval(te,grav*std::exp(h),c),lo=a.eval(te,grav*std::exp(-h),c);
    gravity_error=std::max(gravity_error,std::abs(std::log(hi.T/lo.T)/(2*h)-s.dlnT_dlng));
    if(!(s.P>s.Pgas && s.rho>0 && std::isnan(s.tau)))fail=1;
  }
  std::printf("gravity derivative error %.3e\n",gravity_error);
  if(!(gravity_error<1e-6))fail=1;
  int throws=0;
  try{a.eval(std::pow(10.,lte.back())*1.01,g,c);}catch(const std::domain_error&){++throws;}
  try{a.eval(std::pow(10.,lte.front()),std::pow(10.,lg.back())*1.01,c);}catch(const std::domain_error&){++throws;}
  const auto bad=solar_scaled(.6,.02);
  try{a.eval(std::pow(10.,lte[2]),g,bad);}catch(const std::domain_error&){++throws;}
  std::printf("domain throws %d/3\n",throws);if(throws!=3)fail=1;
  std::printf("%s: %s\n",argv[1],fail?"FAIL":"pass");return fail;
}

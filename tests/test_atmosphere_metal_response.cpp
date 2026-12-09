#include "ember/atmosphere_metal_response.hpp"
#include "ember/atmosphere_metal_interval.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

using namespace ember;
namespace {
int failures{};
void check(bool value, const char *message) {
  std::cout << (value ? "PASS " : "FAIL ") << message << '\n';
  failures += !value;
}
bool near(double a, double b, double tol=1e-9) {
  return std::abs(a-b) <= tol*std::max({std::abs(a), std::abs(b), 1.});
}
template<class F> bool throws(F f) { try { f(); } catch(const std::exception &) { return true; } return false; }
Composition composition(double z, double y=.001) {
  auto c=solar_scaled(.62,z); c.X[1]=y; c.X[2]-=y;
  c.basis=AbundanceBasis::baryon_mass; c.metal_inventory=MetalInventory::gs98; return c;
}
class Gas final : public Eos {
public:
  EosState eval(double t,double rho,const Composition &c) const override {
    EosState s{};
    const double pg=constants::R_gas*c.mu_ions_inv()*rho*t;
    const double pr=constants::a_rad*std::pow(t,4)/3;
    s.P=pg+pr; s.chiRho=pg/s.P; s.chiT=(pg+4*pr)/s.P; return s;
  }
  const char* name() const override { return "test ideal ions plus radiation"; }
};
class Reference final : public Atmosphere {
  const Eos &eos_;
public:
  explicit Reference(const Eos &eos):eos_(eos){}
  AtmosphereState eval(double t,double g,const Composition &c)const override {
    if(std::abs(c.Z()-.02)>1e-12)throw std::invalid_argument("reference composition changed");
    AtmosphereState s{};
    s.T=t*1.4*std::pow(g/1e5,.04)*std::exp(.1*c.X[0]+2*c.X[1]);
    // Radiation is appreciable in this fixture, exposing total/gas pressure mistakes.
    s.Pgas=20*std::pow(t/3500.,-1.7)*std::pow(g/1e5,.8)*std::exp(-.2*c.X[0]+3*c.X[1]);
    const double pr=constants::a_rad*std::pow(s.T,4)/3;
    s.P=s.Pgas+pr; s.tau=100;
    s.dlnT_dlnTeff=1; s.dlnT_dlng=.04;
    s.dlnP_dlnTeff=(-1.7*s.Pgas+4*pr)/s.P;
    s.dlnP_dlng=(.8*s.Pgas+.16*pr)/s.P;
    s.rho=eos_.rho_from_PT(s.T,s.P,c); return s;
  }
  const char* name()const override{return "analytic reference atmosphere";}
};
class BoundedReference final : public Atmosphere {
  const Eos& eos_;const Atmosphere& source_;
public:
  BoundedReference(const Eos& eos,const Atmosphere& source):eos_(eos),source_(source){}
  AtmosphereState eval(double t,double g,const Composition& c)const override {
    if(std::abs(c.Z()-.02)>2.000001e-5)throw std::domain_error("test fixed-Z bound");
    auto q=composition(.02,c.X[1]);q.X[2]+=q.X[0]-c.X[0];q.X[0]=c.X[0];
    auto s=source_.eval(t,g,q);s.rho=eos_.rho_from_PT(s.T,s.P,c,s.rho);return s;
  }
  const char* name()const override{return "test bounded fixed-Z atmosphere";}
};
double dt(double x,double t,double g){return -.1+.02*x+.01*t-.005*g+.004*x*t*g;}
double dp(double x,double t,double g){return .4-.05*x-.02*t+.015*g-.008*x*t*g;}
std::string fixture(int missing=-1,int second_missing=-1,bool hydrogen_plane=false){
  std::ostringstream out;out<<std::setprecision(17)
    <<"EMBER_METAL_ATMOSPHERE_RESPONSE 1\nsource \"synthetic response\"\n"
    <<"approximation \"test separable response\"\nbasis baryon_mass\n"
    <<"reference_Z .02\nsource_Z .01\nmaximum_helium3 .003\ntau 100\n"
    <<"hydrogen 3 .3 .6 .9\nlog_teff 2 3.5 3.7\nlog_g 2 4.9 5.4\ndata\n";
  int i=0;
  for(double x:{.3,.6,.9})for(double t:{3.5,3.7})for(double g:{4.9,5.4}){
    if(i==missing || i==second_missing || (hydrogen_plane && x!=.9))out<<"0\n";
    else out<<"1 "<<dt(x,t,g)<<' '<<dp(x,t,g)<<'\n';
    ++i;
  }
  return out.str();
}
}
int main(){
  Gas eos;Reference reference(eos);std::istringstream input(fixture());
  const auto approximation=MetalResponseAtmosphere::Approximation::separable_gs98_response;
  MetalResponseAtmosphere atmosphere(eos,reference,input,approximation,{.00001});
  const double t=3700,g=1.2e5;
  for(double z:{.01,.015,.02,.020006}){
    auto c=composition(z);const auto s=atmosphere.eval(t,g,c);
    const auto base=reference.eval(t,g,composition(.02));
    const double f=(c.Z()-.02)/(-.01);
    check(near(s.T,base.T*std::exp(f*dt(c.X[0],std::log10(t),std::log10(g)))),"source response and bounded metal continuation");
    check(near(s.Pgas,base.Pgas*std::exp(f*dp(c.X[0],std::log10(t),std::log10(g)))),"gas pressure response is applied before adding radiation");
    const double expected=s.Pgas/(constants::R_gas*c.mu_ions_inv()*s.T);
    check(std::abs(s.rho/expected-1)<1e-8,"density uses the actual metal and isotope abundances");
    const double h=1e-5;
    const auto tp=atmosphere.eval(t*std::exp(h),g,c),tm=atmosphere.eval(t*std::exp(-h),g,c);
    const auto gp=atmosphere.eval(t,g*std::exp(h),c),gm=atmosphere.eval(t,g*std::exp(-h),c);
    check(near(std::log(tp.T/tm.T)/(2*h),s.dlnT_dlnTeff,1e-8)&&near(std::log(gp.T/gm.T)/(2*h),s.dlnT_dlng,1e-8),"temperature derivatives match the combined atmosphere");
    check(near(std::log(tp.P/tm.P)/(2*h),s.dlnP_dlnTeff,1e-8)&&near(std::log(gp.P/gm.P)/(2*h),s.dlnP_dlng,1e-8),"total-pressure derivatives include radiation response");
  }
  check(throws([&]{atmosphere.eval(t,g,composition(.009));}),"metal depletion beyond source coverage rejected");
  check(throws([&]{atmosphere.eval(t,g,composition(.02002));}),"unrequested metal continuation rejected");
  check(throws([&]{atmosphere.eval(t,g,composition(.015,.004));}),"large isotope correction rejected");
  check(throws([&]{atmosphere.eval(3000,g,composition(.015));}),"temperature outside coverage rejected");
  std::istringstream incomplete(fixture(8));
  MetalResponseAtmosphere masked(eos,reference,incomplete,approximation,{});
  check(throws([&]{masked.eval(t,g,composition(.015));}),"missing derivative corner rejected");
  auto edge=composition(.015);edge.X[0]=.6;edge.X[2]+=.02;
  check(!throws([&]{masked.eval(t,g,edge);}),"complete one-sided cell retained at an exact knot");
  {
    std::istringstream plane_input(fixture(-1,-1,true));
    MetalResponseAtmosphere plane(eos,reference,plane_input,approximation,{});
    auto c=composition(.015);c.X[2]+=c.X[0]-.9;c.X[0]=.9;
    const auto a=plane.eval(t,g,c),b=atmosphere.eval(t,g,c);
    check(near(a.T,b.T) && near(a.P,b.P),"exact hydrogen response uses only the measured thermal plane");
    const double h=1e-5;
    const auto tp=plane.eval(t*std::exp(h),g,c),tm=plane.eval(t*std::exp(-h),g,c);
    const auto gp=plane.eval(t,g*std::exp(h),c),gm=plane.eval(t,g*std::exp(-h),c);
    check(near(std::log(tp.T/tm.T)/(2*h),a.dlnT_dlnTeff,1e-8) &&
          near(std::log(gp.T/gm.T)/(2*h),a.dlnT_dlng,1e-8) &&
          near(std::log(tp.P/tm.P)/(2*h),a.dlnP_dlnTeff,1e-8) &&
          near(std::log(gp.P/gm.P)/(2*h),a.dlnP_dlng,1e-8),
          "hydrogen-plane response derivatives agree with finite differences");
    c.X[0]=std::nextafter(.9,0.);c.X[2]+=.9-c.X[0];
    check(throws([&]{plane.eval(t,g,c);}),"hydrogen response cannot extrapolate to a missing adjacent composition");
    std::istringstream hole_input(fixture(8,-1,true));
    MetalResponseAtmosphere hole(eos,reference,hole_input,approximation,{});
    c.X[2]+=c.X[0]-.9;c.X[0]=.9;
    check(throws([&]{hole.eval(t,g,c);}),"hydrogen response still needs all temperature and gravity corners");
  }
  {
    std::istringstream triangular_input(fixture(5,7));
    MetalResponseAtmosphere triangular(eos,reference,triangular_input,approximation,{});
    auto inside=composition(.01);inside.X[0]=.82;inside.X[2]-=.20;
    const double tg=std::pow(10.,5.1);const auto s=triangular.eval(t,tg,inside);
    // Match the reference isotope content explicitly.
    auto rc=inside;for(std::size_t k=METAL_BEGIN;k<METAL_END;++k)rc.X[k]*=2;rc.X[2]-=.01;
    const auto ref=reference.eval(t,tg,rc);
    const double ux=(.82-.6)/.3,ug=(5.1-4.9)/.5;
    const auto expectation=[&](auto f){return (1-ux)*f(.6,std::log10(t),4.9)
      +(ux-ug)*f(.9,std::log10(t),4.9)+ug*f(.9,std::log10(t),5.4);};
    check(near(s.T,ref.T*std::exp(expectation(dt))) && near(s.Pgas,ref.Pgas*std::exp(expectation(dp))),
          "retained triangular columns supply a positive-weight interior interpolation");
    const double h=1e-5;
    const auto tp=triangular.eval(t*std::exp(h),tg,inside),tm=triangular.eval(t*std::exp(-h),tg,inside);
    const auto gp=triangular.eval(t,tg*std::exp(h),inside),gm=triangular.eval(t,tg*std::exp(-h),inside);
    check(near(std::log(tp.T/tm.T)/(2*h),s.dlnT_dlnTeff,1e-8) && near(std::log(gp.T/gm.T)/(2*h),s.dlnT_dlng,1e-8)
       && near(std::log(tp.P/tm.P)/(2*h),s.dlnP_dlnTeff,1e-8) && near(std::log(gp.P/gm.P)/(2*h),s.dlnP_dlng,1e-8),
          "triangular temperature and pressure derivatives match finite differences");
    check(throws([&]{triangular.eval(t,std::pow(10.,5.39),inside);}),"missing corner is not filled by extrapolation outside the triangle");
    for(auto [x,logg]:{std::pair{.82,4.9},std::pair{.9,5.1}}) {
      auto c=inside;c.X[2]+=c.X[0]-x;c.X[0]=x;
      const auto a=triangular.eval(t,std::pow(10.,logg),c),b=atmosphere.eval(t,std::pow(10.,logg),c);
      check(near(a.T,b.T,1e-13) && near(a.P,b.P,1e-13),"triangular values meet complete-cell values on shared edges");
    }
  }
  BoundedReference fixed(eos,reference);
  MetalIntervalAtmosphere joined(eos,atmosphere,fixed,.01998,.01999);
  auto early=composition(.020001,.1);
  const auto a=joined.eval(2800,g,early),b=fixed.eval(2800,g,early);
  check(a.T==b.T && a.P==b.P && a.rho==b.rho,
      "undepleted early star never queries unsupported metal-response temperature or He3");
  for(double z:{.015,.0199799,.01998,.019985,.01999,.0199901}) {
    const auto c=composition(z),preserved=c;const auto s=joined.eval(t,g,c);
    const double h=1e-6;
    const auto tp=joined.eval(t*std::exp(h),g,c),tm=joined.eval(t*std::exp(-h),g,c);
    const auto gp=joined.eval(t,g*std::exp(h),c),gm=joined.eval(t,g*std::exp(-h),c);
    check(c==preserved && std::abs(eos.eval(s.T,s.rho,c).P/s.P-1)<1e-8,
        "metal overlap preserves composition and actual-density boundary");
    check(near(std::log(tp.P/tm.P)/(2*h),s.dlnP_dlnTeff,1e-8) &&
          near(std::log(gp.P/gm.P)/(2*h),s.dlnP_dlng,1e-8),
        "metal overlap pressure derivatives agree with finite differences");
  }
  for(double z:{.01998,.01999}) {
    const auto left=joined.eval(t,g,composition(z-1e-12)),right=joined.eval(t,g,composition(z+1e-12));
    check(std::abs(left.T/right.T-1)<1e-9 && std::abs(left.P/right.P-1)<1e-9,
        "metal overlap has continuous temperature and pressure at both endpoints");
  }
  check(throws([&]{joined.eval(2800,g,composition(.01998));}),
      "depleted star cannot fall back to an unsupported fixed-Z approximation");
  return failures ? 1 : 0;
}

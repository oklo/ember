#include "ember/conduction_molecular.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
using namespace ember;
namespace {
void require(bool v,const char* why){if(!v)throw std::runtime_error(why);}
struct Ionized : Conduction {
  mutable int calls{};
  OpacityState eval(double T,double rho,const Composition& c)const override {
    ++calls;
    if(T<1000)throw std::domain_error("ionized source below1000K");
    return {10*std::pow(T/1000.,.5)*std::pow(rho/.03,-.2)*std::exp(.3*c.h1()+.2*c.X[1]),.5,-.2,.3,0,.2};
  }
  const char* name()const override{return "test ionized source";}
  std::optional<Opacity::DensityRange> density_range(double T,const Composition&)const override {
    if(T<1000)throw std::domain_error("ionized temperature floor");
    return Opacity::DensityRange{1e-8,1e8};
  }
};
template<class F> void rejects(F f){bool yes=false;try{f();}catch(const std::exception&){yes=true;}require(yes,"unsupported state accepted");}
}
int main(){try {
  for(auto a:std::array<std::array<double,3>,5>{{{298.15,0.,.18567},{298.15,.00080844,.18697},
      {298.15,.0144813,.20135},{1000.,.020434,.4883},{600.,.030599,.3590}}})
    require(std::abs(molecular_hydrogen_conductivity(a[0],a[1])[0]/(1e5*a[2])-1)<2e-4,
            "Assael2011 reference mismatch");
  Ionized source;MolecularHydrogenConduction cond(source),scaled(source,10);
  auto pure=solar_scaled(1.,0.);pure.basis=AbundanceBasis::baryon_mass;
  auto at=cond.eval(800,.03,pure);require(source.calls==0,"cold molecular state queried ionized table");
  cond.eval(995.5533,.04013812,pure);
  cond.eval(800,.049,pure);
  cond.eval(800,.055,pure);
  cond.eval(800,.059,pure);
  cond.eval(800,.10,pure);
  cond.eval(800,.119,pure);
  cond.eval(800,.179,pure);
  require(source.calls==0,"neutral envelope queried ionized source below its floor");
  require(std::abs(scaled.eval(800,.03,pure).kappa/at.kappa-.1)<1e-14,"conductivity sensitivity scale");
  const double K=16*constants::sigma_SB*std::pow(800.,3)/(3*.03*at.kappa);
  require(std::abs(K/molecular_hydrogen_conductivity(800,.03*nuclides[0].A)[0]-1)<1e-14,"density mass convention");
  for(double T:{2100.,50000.})require(cond.eval(T,1e4,pure).kappa==source.eval(T,1e4,pure).kappa,"dense core changed");
  for(auto basis:{AbundanceBasis::atomic_mass,AbundanceBasis::baryon_mass})
  for(double X:{.985,.99,.9995})for(double T:{800.,999.,1001.,1200.,1700.,1999.,2001.})
  for(double rho:{.01,.0317,.041,.049,.05,.055,.06,.065,.079,.08,.081,.1,.119,.12,.125,.139,.14,.141,.179,.18,.185,.199,.20,.201}) {
    if(T<1000 && (X<.999 || rho>=.18))continue;
    auto c=solar_scaled(X,0.);c.basis=basis;c.X[1]=.0001;c.X[2]-=.0001;
    const auto a=cond.eval(T,rho,c);const double h=1e-6;
    auto logk=[&](double t,double r,const Composition& cc){return std::log(cond.eval(t,r,cc).kappa);};
    require(std::abs((logk(T*std::exp(h),rho,c)-logk(T*std::exp(-h),rho,c))/(2*h)-a.dlnk_dlnT)<2e-6,"thermal derivative");
    // The cubic join is C1. Cancel the linear finite-difference error when
    // the stencil straddles an endpoint with unequal second derivatives.
    auto density_difference=[&](double step){
      return (logk(T,rho*std::exp(step),c)-logk(T,rho*std::exp(-step),c))/(2*step);
    };
    require(std::abs(2*density_difference(h/2)-density_difference(h)-a.dlnk_dlnRho)<2e-6,"density derivative");
    for(unsigned i:{0,1}) {
      auto p=c,m=c;p.X[i]+=h;p.X[2]-=h;m.X[i]-=h;m.X[2]+=h;
      require(std::abs((logk(T,rho,p)-logk(T,rho,m))/(2*h)-(i==0?a.dlnk_dX:a.dlnk_dY3))<1e-4,"composition derivative");
    }
  }
  require(cond.density_range(800,pure)->max==.18,"cold density support");
  rejects([&]{cond.eval(800,.185,pure);});rejects([&]{cond.eval(80,.03,pure);});
  rejects([&]{cond.eval(NAN,.03,pure);});rejects([&]{cond.eval(1000,-1,pure);});
  auto invalid=pure;invalid.X[0]=1.01;rejects([&]{cond.eval(800,.03,invalid);});
  rejects([&]{MolecularHydrogenConduction bad(source,0);});
  rejects([&]{molecular_hydrogen_conductivity(2001,.03);});
  rejects([&]{molecular_hydrogen_conductivity(1000,.21);});
  std::cout<<"molecular conduction reference, derivatives, mass basis and domains passed\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}

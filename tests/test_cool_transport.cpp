#include "ember/opacity_cool_dense.hpp"
#include "ember/conduction_cool.hpp"
#include <iostream>
using namespace ember;
namespace {
void require(bool v,const char* message) {if(!v)throw std::runtime_error(message);}
template<class F>void rejects(F f) {bool no=false;try{f();}catch(const std::exception&){no=true;}require(no,"invalid request accepted");}
struct GasOpacity : Opacity {
  OpacityState eval(double T,double rho,const Composition& c)const override {
    const double t=std::log(T/5000.),r=std::log(rho/.125);
    if(std::log10(rho)-3*(std::log10(T)-6)>6+1e-12)throw std::domain_error("source edge");
    const double slope=.6+.1*t+.3*c.X[0]-.4*c.Z()+.2*c.X[1];
    return {std::exp(.4*t+slope*r),.4+.1*r,slope,.3*r,-.4*r,.2*r};
  }
  const char* name()const override{return "analytic opacity";}
  std::optional<DensityRange> density_range(double T,const Composition&)const override {
    return DensityRange{1e-9,std::pow(10.,6+3*(std::log10(T)-6))};
  }
};
struct Ionized : Conduction {
  OpacityState eval(double T,double rho,const Composition&)const override {
    if(T<1000)throw std::domain_error("source floor");
    return {100*std::sqrt(T/1000.)/rho,.5,-1,0,0,0};
  }
  const char* name()const override{return "analytic conduction";}
};
}
int main(){try {
  const auto c=solar_scaled(.7,.02);GasOpacity source;
  for(double scale:{.1,1.,10.}) {
    CoolDenseOpacity opacity(source,6.,8.,scale);
    for(double T:{3500.,6000.,10000.})for(double logR:{5.99,6.001,6.03,6.09,6.11,7.9}) {
      const double rho=std::pow(10.,logR+3*(std::log10(T)-6)),h=1e-6;
      const auto a=opacity.eval(T,rho,c);
      const auto lk=[&](double t,double r){return std::log(opacity.eval(t,r,c).kappa);};
      require(std::abs((lk(T*std::exp(h),rho)-lk(T*std::exp(-h),rho))/(2*h)-a.dlnk_dlnT)<3e-6,"cool opacity thermal derivative");
      require(std::abs((lk(T,rho*std::exp(h))-lk(T,rho*std::exp(-h)))/(2*h)-a.dlnk_dlnRho)<3e-6,"cool opacity density derivative");
      for(auto [index,derivative]:{std::pair{0,a.dlnk_dX},std::pair{1,a.dlnk_dY3},
            std::pair{static_cast<int>(Species::Zrest),a.dlnk_dZ}}) {
        auto plus=c,minus=c;plus.X[index]+=h;plus.X[2]-=h;minus.X[index]-=h;minus.X[2]+=h;
        const double fd=std::log(opacity.eval(T,rho,plus).kappa/opacity.eval(T,rho,minus).kappa)/(2*h);
        require(std::abs(fd-derivative)<3e-6,"cool opacity composition derivative");
      }
      if(logR<6)require(std::abs(a.kappa/source.eval(T,rho,c).kappa-1)<1e-13,"source domain changed");
      require(opacity.density_range(T,c)->max>=rho,"declared range missing");
    }
    for(double logR:{6.,6.1}) {
      const double r=std::pow(10.,logR-6)*.125,h=1e-9;
      const auto a=opacity.eval(5000,r*std::exp(-h),c),b=opacity.eval(5000,r*std::exp(h),c);
      require(std::abs(a.kappa/b.kappa-1)<1e-7 && std::abs(a.dlnk_dlnRho-b.dlnk_dlnRho)<1e-6,"cool opacity join");
    }
    rejects([&]{opacity.eval(5000,100,c);});rejects([&]{opacity.eval(NAN,.1,c);});
  }
  rejects([&]{CoolDenseOpacity o(source,6,8.1,1);});
  rejects([&]{CoolDenseOpacity o(source,6,8,0);});
  auto ion=std::make_shared<Ionized>();CoolSpitzerConduction cond(ion);
  for(double T:{300.,450.,999.,1000.,2000.}) {
    const auto a=cond.eval(T,.3,c);const double h=1e-6;
    require(std::abs(a.kappa/(100*std::sqrt(T/1000.)/.3)-1)<1e-14,"Spitzer scaling");
    auto lk=[&](double t,double r){return std::log(cond.eval(t,r,c).kappa);};
    require(std::abs((lk(T*std::exp(h),.3)-lk(T*std::exp(-h),.3))/(2*h)-a.dlnk_dlnT)<1e-7,"Spitzer thermal derivative");
    require(std::abs((lk(T,.3*std::exp(h))-lk(T,.3*std::exp(-h)))/(2*h)-a.dlnk_dlnRho)<1e-7,"Spitzer density derivative");
    if(T>=1000)require(a.kappa==ion->eval(T,.3,c).kappa,"conduction source changed");
  }
  rejects([&]{cond.eval(0,.3,c);});rejects([&]{CoolSpitzerConduction invalid(nullptr);});
  std::cout<<"cool opacity and conductivity approximations: derivatives, joins, source preservation and limits pass\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}

#include "ember/opacity_plasma_cutoff.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace ember;
namespace {
void check(bool value,const char* message) {if(!value)throw std::runtime_error(message);}
void near(double a,double b,double tolerance,const char* message,const char* detail="") {
  if(!std::isfinite(a+b) || std::abs(a-b)>tolerance*std::max(1.,std::abs(b))) {
    std::cerr<<message<<' '<<detail<<": "<<a<<" != "<<b<<'\n';throw std::runtime_error(message);
  }
}
// Smooth analytic inner opacity with complete derivatives; counts calls.
struct Inner : Opacity {
  mutable int calls=0;bool refuse=false;
  OpacityState eval(double T,double rho,const Composition& c) const override {
    ++calls;if(refuse)throw std::domain_error("inner source refused");
    return {3*std::pow(T/1e4,-1.5)*std::pow(rho,.4)*std::exp(.3*c.X[0]+2*c.Z()+.7*c.X[1]),-1.5,.4,.3,2,.7};
  }
  const char* name() const override {return "analytic inner";}
};
Composition mix(double X,double Y3,double Z) {
  Composition c;c.basis=AbundanceBasis::baryon_mass;
  c.X[0]=X;c.X[1]=Y3;for(std::size_t i=METAL_BEGIN;i<METAL_END;++i)c.X[i]=Z/(METAL_END-METAL_BEGIN);
  c.X[2]=1-X-Y3-Z;return c;
}
bool same(const OpacityState& a,const OpacityState& b) {
  return a.kappa==b.kappa && a.dlnk_dlnT==b.dlnk_dlnT && a.dlnk_dlnRho==b.dlnk_dlnRho
      && a.dlnk_dX==b.dlnk_dX && a.dlnk_dZ==b.dlnk_dZ && a.dlnk_dY3==b.dlnk_dY3;
}
double frequency_ratio(double T,double rho,const Composition& c) {
  const auto e=PlasmaCutoffOpacity::free_electrons(rho,c);double d;
  return e.per_gram>0?std::exp(PlasmaCutoffOpacity::log_frequency_ratio(T,rho,e.per_gram,d)):0;
}
// T at which x takes the requested value (x ~ 1/T at fixed density).
double temperature_for(double x,double rho,const Composition& c) {return 1e6*frequency_ratio(1e6,rho,c)/x;}

void derivatives(const PlasmaCutoffOpacity& op,double T,double rho,const Composition& c,const char* label) {
  const auto a=op.eval(T,rho,c);
  constexpr double h=1e-5;
  const auto lk=[&](double t,double r,const Composition& q){return std::log(op.eval(t,r,q).kappa);};
  near(a.dlnk_dlnT,(lk(T*std::exp(h),rho,c)-lk(T*std::exp(-h),rho,c))/(2*h),2e-5,label,"dlnk_dlnT");
  near(a.dlnk_dlnRho,(lk(T,rho*std::exp(h),c)-lk(T,rho*std::exp(-h),c))/(2*h),2e-5,label,"dlnk_dlnRho");
  const auto direction=[&](int k,double q) {
    auto d=c;d.X[2]-=q;
    if(k==0)d.X[0]+=q;else if(k==2)d.X[1]+=q;
    else for(std::size_t i=METAL_BEGIN;i<METAL_END;++i)d.X[i]+=q*c.X[i]/c.Z();
    return d;
  };
  near(a.dlnk_dX,(lk(T,rho,direction(0,h))-lk(T,rho,direction(0,-h)))/(2*h),2e-5,label,"dlnk_dX");
  near(a.dlnk_dZ,(lk(T,rho,direction(1,h))-lk(T,rho,direction(1,-h)))/(2*h),2e-5,label,"dlnk_dZ");
  near(a.dlnk_dY3,(lk(T,rho,direction(2,h))-lk(T,rho,direction(2,-h)))/(2*h),2e-5,label,"dlnk_dY3");
}
}

int main()try {
  // Rosseland tail: quadrature, continuity at the closed-form switch, and its derivative.
  for(double x:{2.,5.,12.,20.,27.}) {
    double s;const double lf=log_rosseland_tail(x,s);
    long double integral=0;const int n=200000;const double top=x+80,du=(top-x)/n;
    for(int i=0;i<=n;++i){const double u=x+i*du,e=std::expm1(u);
      integral+=(i==0||i==n?.5L:1.L)*u*u*u*u*std::exp(u)/(e*e)*du;}
    constexpr double p=std::numbers::pi;
    near(lf,std::log(15/(4*p*p*p*p)*(double)integral),1e-7,"Rosseland tail quadrature");
    double s1,s2;
    near(s,(log_rosseland_tail(x*1.0001,s1)-log_rosseland_tail(x/1.0001,s2))/(2*std::log(1.0001)),1e-6,"tail slope");
  }
  {double s1,s2;near(log_rosseland_tail(30-1e-9,s1),log_rosseland_tail(30,s2),1e-10,"tail switch");near(s1,s2,1e-9,"tail switch slope");}

  Inner inner;PlasmaCutoffOpacity op(inner);
  // Neutral and partly ionized matter never activates from total nuclear charge.
  const auto unchanged=[&](double T,double rho,const Composition& c,const char* label) {
    check(PlasmaCutoffOpacity::free_electrons(rho,c).per_gram==0,label);
    check(same(op.eval(T,rho,c),inner.eval(T,rho,c)),label);
  };
  unchanged(1000,.05,mix(1,0,0),"neutral molecular hydrogen");
  unchanged(3000,1.,mix(.7,0,.02),"dense molecular H/He");
  unchanged(5000,10.,mix(1,0,0),"hydrogen below the pressure-ionization range");
  unchanged(1e5,1e-3,mix(1,0,0),"thermally ionized low-density hydrogen");
  unchanged(2e4,300.,mix(0,0,.02),"helium below the pressure-ionization range");
  unchanged(2e4,300.,mix(0,0,.16),"metal-rich helium below the range");
  // Above the range the estimate counts H and He electrons only.
  {const auto c=mix(1e-6,1e-3,.02);const auto e=PlasmaCutoffOpacity::free_electrons(1e5,c);
   near(e.per_gram,c.X[0]+c.X[1]*2/3.+c.X[2]/2+0*c.mu_elec_inv(),1e-12,"dense core electron count");
   check(e.per_gram<c.mu_elec_inv(),"metal electrons excluded");near(e.dln_dlnrho,1,1e-14,"full admission");}
  // Deep cutoff: the inner chain is not consulted, so its refusal is not reached.
  inner.refuse=true;
  for(const auto& [T,rho,c]:{std::tuple{3e4,1e5,mix(1e-7,1e-3,.02)},std::tuple{2e4,26.,mix(1,0,0)}}) {
    check(frequency_ratio(T,rho,c)>PlasmaCutoffOpacity::x_full,"deep cutoff state");
    const auto k=op.eval(T,rho,c);check(k.kappa>1e10 && std::isfinite(k.kappa),"cut opacity");
  }
  // In the blend the inner chain is required; its refusal propagates.
  {const auto c=mix(1,0,0);const double T=temperature_for(45,26.,c);bool threw=false;
   try{op.eval(T,26.,c);}catch(const std::domain_error&){threw=true;}check(threw,"blend keeps the inner refusal");}
  inner.refuse=false;
  // Continuity at both blend ends and derivatives through the frequency and density ramps.
  {const auto c=mix(1,0,0);
   for(double x:{PlasmaCutoffOpacity::x_none,PlasmaCutoffOpacity::x_full}) {
     const double T=temperature_for(x,26.,c);
     near(op.eval(T*(1-1e-9),26.,c).kappa,op.eval(T*(1+1e-9),26.,c).kappa,1e-6,"blend continuity");
   }}
  for(const auto& [x,rho,c,label]:{std::tuple{44.,26.,mix(.999,1e-4,1e-9),"hydrogen blend"},
      std::tuple{44.,15.,mix(.999,1e-4,1e-9),"hydrogen density ramp"},
      std::tuple{60.,15.,mix(.999,1e-4,1e-9),"hydrogen density ramp, cut"},
      std::tuple{46.,450.,mix(1e-3,1e-3,.02),"helium density ramp"},
      std::tuple{65.,1e5,mix(1e-6,1e-3,.02),"dense core"}})
    derivatives(op,temperature_for(x,rho,c),rho,c,label);
  {auto c=mix(.01,.02,.02);c.metal_inventory=MetalInventory::gs98;
   derivatives(op,temperature_for(46.,450.,c),450.,c,"GS98 helium density ramp");}
  // Trace H supplies the electrons below the helium admission. A fixed absolute
  // composition difference would cross X=0 here and incorrectly return zero.
  {const auto c=mix(1e-10,0,0);const double rho=100,T=temperature_for(45.,rho,c),h=1e-14;
   auto up=c,down=c;up.X[0]+=h;up.X[2]-=h;down.X[0]-=h;down.X[2]+=h;
   const auto a=op.eval(T,rho,c);
   near(a.dlnk_dX,(std::log(op.eval(T,rho,up).kappa)-std::log(op.eval(T,rho,down).kappa))/(2*h),
        2e-5,"trace-H derivative without an absolute perturbation floor");}
  // The cap keeps a finite opacity and response.
  {const auto c=mix(1e-6,1e-3,.02);const auto k=op.eval(1e3,1e6,c);
   check(std::log(k.kappa)==PlasmaCutoffOpacity::maximum_log_kappa && k.dlnk_dlnT==0,"finite cap");}
  bool rejected=false;try{PlasmaCutoffOpacity bad(inner,1.);}catch(const std::invalid_argument&){rejected=true;}
  check(rejected,"base range");
  std::cout<<"plasma cutoff opacity tests passed\n";
  return 0;
}catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}

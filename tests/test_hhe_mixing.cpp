#include "ember/detail/hhe_mixing.hpp"
#include "ember/cold_helium_base.hpp"
#include <iostream>
#include <cmath>
#include <stdexcept>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* text){if(!ok){++failures;std::cerr<<text<<'\n';}}
Composition composition(double X,double Y3=0,double Z=0){
 auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;
 c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;return c;
}
// Direct scalar form of PC13 equations 34--40. The runtime rationalizes the
// trace-abundance cancellation and differentiates it with Taylor arithmetic.
std::array<double,2> reference(double T,double rho,const Composition&c){
 using F=long double;
 const F nH=c.X[0],nHe=c.X[1]/3.L+c.X[2]/4.L,n=nH+nHe,x=nH/n,y=nHe/n;
 const F z1=x+2*y,z2=x+4*y,z52=x+powl(2,2.5L)*y,z53=x+powl(2,5.L/3)*y;
 const F ye=nH+2*nHe+gs98_ion_moment(1)*c.Z();
 const F rs=cbrtl(3/(4*std::numbers::pi_v<F>*rho*ye/constants::amu))/detail::ioffe::bohr;
 const F gamma=detail::ioffe::hartree_k/(rs*T),alpha=powl(z1*z1/z2,.2L);
 const F delta=(x*powl(2,1.5L)+2*powl(3,1.5L)*y-powl(z2+z1,1.5L)/sqrtl(z1))/z52;
 const F a=(2.6L*delta+14*delta*delta*delta)/(1-alpha),b=.0117L*powl(z2/z1/z1,2)*a;
 const F ga=powl(gamma*z53,alpha),beta=1.5L/alpha-1;
 const F liquid=powl(gamma,1.5L)*z52/sqrtl(3)*delta/((1+a*ga)*powl(1+b*ga,beta));
 const F xx=y/2+y*y/2,solid=.012L*xx*(1-xx)*.75L*z53*gamma;
 return {double(constants::R_gas*n*liquid),double(constants::R_gas*n*solid)};
}
}
int main(){
 using J=detail::hhe_mixing::J;
 for(double X:{1e-6,.0008,.012,.06,.2,.5,.998}){
  const auto c=composition(X,.001);const double T=60000,rho=4000;
  const auto v=detail::hhe_mixing::corrections(T,rho,c);
  const auto r=reference(T,rho,c);
  for(int b=0;b<2;++b)check(std::abs(v[b].value()-r[b])<1e-8*std::max(1.,std::abs(r[b])),"published scalar formula");
  // Third derivatives from finite differences of the second derivatives,
  // including thermal/composition mixed responses used by transport.
  for(unsigned a=0;a<5;++a){
   const double h=a<2?1e-4:(a==2?std::min(1e-6,.02*X):1e-6);
   auto cp=c,cm=c;double tp=T,tm=T,rp=rho,rm=rho;
   if(a==0){tp*=std::exp(h);tm*=std::exp(-h);}
   else if(a==1){rp*=std::exp(h);rm*=std::exp(-h);}
   else if(a==2){cp=composition(X+h,.001);cm=composition(X-h,.001);}
   else if(a==3){cp=composition(X,.001+h);cm=composition(X,.001-h);}
   else {cp=composition(X,.001,h);cm=composition(X,.001,-h);}
   const auto plus=detail::hhe_mixing::corrections(tp,rp,cp),minus=detail::hhe_mixing::corrections(tm,rm,cm);
   for(const auto&p:J::layout.powers){
    unsigned order=0;for(auto x:p)order+=x;if(order>2)continue;
    auto q=p;++q[a];
    for(int b=0;b<2;++b){
     const double expected=v[b].derivative(q),fd=(plus[b].derivative(p)-minus[b].derivative(p))/(2*h);
     const bool ok=std::abs(fd-expected)<3e-5*std::max({1.,std::abs(expected),std::abs(v[b].derivative(p))});
     if(!ok){std::cerr<<"X="<<X<<" axis="<<a<<" branch="<<b<<" orders=";
       for(auto z:p)std::cerr<<z;std::cerr<<" difference="<<fd<<" analytic="<<expected<<'\n';}
     check(ok,"differentiated correction");
    }
   }
  }
 }
 for(double X:{0.,1.}){
  const auto v=detail::hhe_mixing::corrections(60000,4000,composition(X));
  for(const auto&f:v){check(std::abs(f.value())<1e-7,"pure-species correction vanishes");
   for(double x:f.c)check(std::isfinite(x),"finite pure-species derivatives");}
 }
 ColdHeliumOptions plain,pc13;pc13.nonlinear_hhe_mixing=true;
 const auto c=composition(.012,.001);
 const double T=3e5,rho=4000;
 const auto a=cold_helium_material_jets(T,rho,c,10,plain),b=cold_helium_material_jets(T,rho,c,10,pc13);
 const auto d=detail::hhe_mixing::jets(detail::hhe_mixing::corrections(T,rho,c)[0]);
 for(unsigned k=0;k<10;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
  check(std::abs((b[k][i][j]-a[k][i][j])-d[k][i][j])<2e-6*std::max(1.,std::abs(d[k][i][j])),"material uses the same liquid correction");
 MixturePhaseOptions phase;phase.nonlinear_hhe_mixing=true;phase.reduced_hydrogen_anharmonic=true;
 phase.liquid_continuation_gamma=200;
 bool refused=false;
 try{ion_mixture_phase_difference_jets(53000,2240,composition(.012,4e-7),10,phase);}
 catch(const std::domain_error&){refused=true;}
 check(refused,"unsupported hydrogen-bearing crystal still refuses");
 // Transport must use the same phase choice as the EOS.
 ColdHeliumOptions host;host.mixture_phase=true;host.nonlinear_hhe_mixing=true;
 host.liquid_continuation_gamma=200;host.reduced_hydrogen_anharmonic=true;
 const auto trace=composition(.0008,1e-5);
 const auto w=cold_helium_solid_response(80000,10000,trace,host);
 const auto direct=ion_mixture_phase_weight_response(80000,10000,trace,phase);
 for(unsigned i=0;i<6;++i)check(std::abs(w[i]-direct[i])<1e-10*std::max(1.,std::abs(direct[i])),"EOS and mobility use the same phase");
 return failures?1:0;
}

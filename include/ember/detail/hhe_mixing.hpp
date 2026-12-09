#pragma once
#include "ember/constants.hpp"
#include "ember/detail/taylor3.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/ion_phase.hpp"
namespace ember::detail::hhe_mixing {
using J=detail::Taylor3<5>;
inline J power(const J& x,double p){return detail::exp(p*detail::log(x));}
// Potekhin & Chabrier (2013), https://arxiv.org/abs/1212.3405, equations 34--40.
// Returns the liquid and solid corrections to F/T per gram. This is the
// H/He contribution only: metal cross terms and isotope quantum corrections
// to mixing are not supplied.
// Classical mixing correction with quantum OCP branches;
// H/He only, not a metal partition or a liquid--solid coexistence calculation.
// A rationalized Debye--Huckel difference avoids cancellation at trace abundance.
inline std::array<J,2> corrections(double T,double rho,const Composition& c){
 auto lt=J::variable(std::log(T),0),lr=J::variable(std::log(rho),1);
 auto X=J::variable(c.X[0],2),Y3=J::variable(c.X[1],3),Z=J::variable(c.Z(),4);
 auto nH=X,nHe=Y3/3.+(1-X-Y3-Z)/4.,n=nH+nHe;
 auto x=nH/n,y=1-x,zm=2-x;
 auto ye=X+(2./3)*Y3+.5*(1-X-Y3-Z)+gs98_ion_moment(1)*Z;
 auto gamma=detail::ioffe::plasma(lt,lr+detail::log(ye/constants::amu),1.,1.).gami;
 const double a=48*std::sqrt(6.)-108,b=52-24*std::sqrt(6.);
 auto aa=6*std::sqrt(3.)+(2*std::sqrt(2.)-6*std::sqrt(3.))*x;
 auto root=detail::sqrt(power(6-4*x,3.)/zm);
 auto dif_over_u=zm*(a+b*x)/(aa+root);
 auto u=x*y/(zm*zm),dif=dif_over_u*u;
 auto z52=x+std::pow(2.,2.5)*y,z53=x+std::pow(2.,5./3)*y;
 auto dr=dif/z52,p3=power(1+u,-.2);
 J ratio;
 if(u.value()<.005){
  ratio=J(-86764./1953125);for(double coefficient:{169./3125,-1063./15625,56./625,-79./625,.2,-.4,3.,5.})ratio=coefficient+u*ratio;
 }else ratio=u/(1-p3);
 auto d0=(dif_over_u/z52)*(2.6+14*dr*dr)*ratio;
 auto gp=d0*detail::exp(p3*detail::log(gamma*z53));
 // The exponent depends on composition: retain its derivatives.
 auto liquid=dif*gamma*detail::sqrt(gamma/3.)/(1+gp)*detail::exp(-(1.5/p3-1)*detail::log(1+.0117*(1+u)*(1+u)*gp));
 auto z=y*(.5+.5*y),one_minus_z=x*(1+.5*y);
 auto solid=.012*z*one_minus_z*.75*(x+std::pow(2.,5./3)*y)*gamma;
 return {constants::R_gas*n*liquid,constants::R_gas*n*solid};
}
inline std::array<HelmholtzJet,10> jets(const J& f){
 std::array<HelmholtzJet,10> out{};using P=J::Powers;
 for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[0][i][j]=f.derivative(P{i,j,0,0,0});
 for(unsigned a=0;a<3;++a)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j){P p{i,j,0,0,0};p[2+a]=1;out[1+a][i][j]=f.derivative(p);}
 unsigned ch=4;for(unsigned a=0;a<3;++a)for(unsigned b=a;b<3;++b,++ch)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j){P p{i,j,0,0,0};++p[2+a];++p[2+b];out[ch][i][j]=f.derivative(p);}
 return out;
}
}

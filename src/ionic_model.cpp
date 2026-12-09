// FreeEOS 3.0 Coulomb model 5: DeWitt, Slattery & Chabrier (1995).
// Its fully ionized mean-coupling reconstruction is replaced by PC13 ionic
// terms within the assessed density, degeneracy and coupling overlap.
#include "ember/ionic_model.hpp"
#include "ember/detail/hhe_mixing.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/detail/ion_mixture.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/constants.hpp"
namespace ember {
namespace {
using J=detail::Taylor3<5>;
using Jets=std::array<HelmholtzJet,10>;
inline J warm_coulomb(double T,double rho,const Composition&c){
 const J lt=J::variable(std::log(T),0),lr=J::variable(std::log(rho),1),
   X=J::variable(c.X[0],2),Y=J::variable(c.X[1],3),Z=J::variable(c.Z(),4),H4=1-X-Y-Z;
 const J n0=X+Y/3+H4/4+gs98_ion_moment(0)*Z,
   ye=X+2*Y/3+H4/2+gs98_ion_moment(1)*Z,
   n2=X+4*Y/3+H4+gs98_ion_moment(2)*Z;
 const J ne=exp(lr)*ye/constants::amu;
 constexpr double pi=3.14159265358979323846,me=9.1093837015e-28,c_light=2.99792458e10,hbar=1.054571817e-27;
 const J x=(hbar/(me*c_light))*std::cbrt(3*pi*pi)*exp(log(ne)/3);
 // Leading degenerate ideal-electron susceptibility; all derivatives from
 // this scalar approximation. Its accuracy is checked against FreeEOS.
 const J theta=3*constants::kB*exp(lt)*sqrt(1+x*x)/(me*c_light*c_light*x*x);
 const J s0=n0+ye*theta,s2=n2+ye*theta;
 constexpr double e2_over_k=detail::ioffe::hartree_k*detail::ioffe::bohr;
 const J gamma=std::cbrt(4*pi/3)*e2_over_k*exp((lr-std::log(constants::amu))/3-lt)*s2/exp((2./3)*log(s0));
 if(gamma.value()<1)throw std::domain_error("FreeEOS Coulomb component: below strong branch");
 const J g=.899126*gamma-1.8895265601852429*exp(.321308*log(gamma))
    +.4198751021664468*log(gamma)+1.5346876232648063;
 return -constants::R_gas*s0*g;
}
inline J rising(const J&x,double lo,double hi){
 if(x.value()<=lo)return J(0);
 if(x.value()>=hi)return J(1);
 const J u=(x-lo)/(hi-lo);
 return u*u*u*(10+u*(-15+6*u));
}
inline J source_weight(double T,double rho,const Composition&c){
 const J lt=J::variable(std::log(T),0),lr=J::variable(std::log(rho),1),X=J::variable(c.X[0],2),Y=J::variable(c.X[1],3),Z=J::variable(c.Z(),4),H4=1-X-Y-Z;
 const J ye=X+2*Y/3+H4/2+gs98_ion_moment(1)*Z;
 constexpr double pi=3.14159265358979323846,me=9.1093837015e-28,cl=2.99792458e10,hbar=1.054571817e-27;
 const J ne=exp(lr)*ye/constants::amu,x=(hbar/(me*cl))*std::cbrt(3*pi*pi)*exp(log(ne)/3);
 const J Ef=me*cl*cl*(sqrt(1+x*x)-1),tr=constants::kB*exp(lt)/Ef;
 const J theta=3*constants::kB*exp(lt)*sqrt(1+x*x)/(me*cl*cl*x*x);
 const J s0=X+Y/3+H4/4+gs98_ion_moment(0)*Z+ye*theta,s2=X+4*Y/3+H4+gs98_ion_moment(2)*Z+ye*theta;
 const J gamma=std::cbrt(4*pi/3)*(detail::ioffe::hartree_k*detail::ioffe::bohr)*exp((lr-std::log(constants::amu))/3-lt)*s2/exp((2./3)*log(s0));
 const double upper=.1;
 const double low_rho=100.,full_rho=1000.;
 return rising(lr,std::log(low_rho),std::log(full_rho))*(1-rising(log(tr),std::log(.025),std::log(upper)))*rising(log(gamma),0,std::log(2.));
}
inline J unpack(const Jets&j){
 constexpr unsigned fac[]={1,1,2,6};
 constexpr std::array<std::array<unsigned,3>,10> cp{{
   {0,0,0},{1,0,0},{0,1,0},{0,0,1},{2,0,0},
   {1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}}};
 J p;
 for(unsigned k=0;k<10;++k){
   const auto c=cp[k];
   const unsigned order=c[0]+c[1]+c[2];
   for(unsigned a=0;a+order<=3;++a)for(unsigned b=0;a+b+order<=3;++b){
     const unsigned code=a+(b<<2)+(c[0]<<4)+(c[1]<<6)+(c[2]<<8);
     p.c[J::layout.lookup[code]]=j[k][a][b]/(fac[a]*fac[b]*fac[c[0]]*fac[c[1]]*fac[c[2]]);
   }
 }
 return p;
}
inline Jets pc_jets(double t,double r,const Composition&c,std::size_t n){
 auto result=detail::common_density_ion_jets(t,r,c,n,[](double lt,double ln,double A,double Z){
   using K=detail::Taylor3<2>;const auto p=detail::ioffe::plasma(K::variable(lt,0),K::variable(ln,1),A,Z);
   const auto f=(constants::R_gas/A)*(detail::ioffe::fition9_continued(p.gami,200.)+detail::ioffe::fscr_liquid(p));
   HelmholtzJet j{};
   for(unsigned i=0;i<4;++i)for(unsigned k=0;i+k<=3;++k)
     j[i][k]=f.derivative({i,k});
   return j;
 });
 const auto nonlinear=detail::hhe_mixing::jets(detail::hhe_mixing::corrections(t,r,c)[0]);
 for(std::size_t k=0;k<n;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)result[k][i][j]+=nonlinear[k][i][j];
 return result;
}
} // namespace

std::array<HelmholtzJet,10> dense_ionic_correction(double t,double r,const Composition&c){
 const auto w=source_weight(t,r,c);
 if(w.value()==0)return {};
 return detail::hhe_mixing::jets(w*(unpack(pc_jets(t,r,c,10))-warm_coulomb(t,r,c)));
}

}

#include "ember/ion_phase.hpp"
#include "ember/conduction_molecular.hpp"
#include "ember/constants.hpp"
#include <cmath>
#include <limits>

namespace ember {
namespace {
void check(double T,double rho,const Composition& c) {
  if(!std::isfinite(T) || !std::isfinite(rho) || T<=0 || rho<=0 ||
     !std::isfinite(c.sum()) || std::abs(c.sum()-1)>1e-10)
    throw std::domain_error("MolecularHydrogenConduction: invalid state");
  for(double x:c.X)if(!std::isfinite(x) || x<0)
    throw std::domain_error("MolecularHydrogenConduction: invalid abundance");
}
std::array<double,2> rising(double x,double lo,double hi) {
  if(x<=lo)return {0,0};
  if(x>=hi)return {1,0};
  const double u=(x-lo)/(hi-lo);
  return {u*u*(3-2*u),6*u*(1-u)/(hi-lo)};
}
std::array<double,4> neutral_weight(double T,double rho,const Composition& c) {
  if(c.Z()>1e-8)return {};
  const auto t=rising(std::log(T),std::log(1000.),std::log(2000.));
  const auto r=rising(std::log(rho),std::log(.18),std::log(.20));
  const auto x=rising(c.X[0],.98,.999);
  return {(1-t[0])*(1-r[0])*x[0],-t[1]*(1-r[0])*x[0],
          -(1-t[0])*r[1]*x[0],(1-t[0])*(1-r[0])*x[1]};
}
}

std::array<double,3> molecular_hydrogen_conductivity(double T,double rho) {
  // Cold closure: below the 100 K fit edge continue as a power law in T with the edge slope.
  if(ion_mixture_phase_cold_interface && std::isfinite(T) && T>0 && T<100) {
    auto edge=molecular_hydrogen_conductivity(100.,rho);
    edge[0]*=std::pow(T/100.,edge[1]);
    return edge;
  }
  if(!std::isfinite(T) || !std::isfinite(rho) || T<100 || T>2000 || rho<0 || rho>.202)
    throw std::domain_error("molecular hydrogen conductivity: outside bounded fluid approximation");
  const double t=T/33.145,r=rho*1000/31.262;
  constexpr std::array a{-.340976,4.58820,-1.45080,.326394,.00316939,.000190592,-.000001139};
  constexpr std::array b{138.497,-22.1878,4.57151,1.};
  constexpr std::array b1{.0363081,-.0207629,.0314810,-.0143097,.00174980};
  constexpr std::array b2{.00183370,-.00886716,.0158260,-.0106283,.00280673};
  double n=0,d=0,nt=0,dt=0;
  for(unsigned i=0;i<a.size();++i){const double v=a[i]*std::pow(t,i);n+=v;nt+=i*v;}
  for(unsigned i=0;i<b.size();++i){const double v=b[i]*std::pow(t,i);d+=v;dt+=i*v;}
  double k=n/d,kt=nt/d-n*dt/(d*d),kr=0;
  for(unsigned i=0;i<5;++i) {
    const double q=std::pow(r,i+1),v=(b1[i]+b2[i]*t)*q;
    k+=v;kt+=b2[i]*t*q;kr+=(i+1)*v;
  }
  if(!(k>0) || !std::isfinite(k+kt+kr))
    throw std::domain_error("molecular hydrogen conductivity: nonphysical response");
  return {k*1e5,kt*1e5,kr*1e5};
}

MolecularHydrogenConduction::MolecularHydrogenConduction(const Conduction& source,double scale)
    :source_(source),scale_(scale) {
  if(!std::isfinite(scale) || scale<.1 || scale>10)
    throw std::invalid_argument("molecular hydrogen conductivity scale must be in [0.1,10]");
}

OpacityState MolecularHydrogenConduction::eval(double T,double rho,const Composition& c) const {
  check(T,rho,c);
  const auto w=neutral_weight(T,rho,c);
  if(w[0]==0)return source_.eval(T,rho,c);
  // The correlation uses actual mass density. Stellar abundances can instead
  // conserve baryon mass; include that conversion and its composition slopes.
  double mass=1,massX=0,massY=0;
  if(c.basis==AbundanceBasis::baryon_mass) {
    mass=0;
    for(std::size_t i=0;i<NSPEC;++i)mass+=c.X[i]*nuclides[i].A/mass_numbers[i];
    massX=nuclides[0].A-nuclides[2].A/4;
    massY=nuclides[1].A/3-nuclides[2].A/4;
  }
  const auto m=molecular_hydrogen_conductivity(T,rho*mass);
  const double factor=16*constants::sigma_SB*T*T*T/(3*rho);
  double ki=0,kti=0,kri=0,kxi=0,kyi=0;
  if(w[0]<1) {
    const auto s=source_.eval(T,rho,c);
    ki=factor/s.kappa;kti=ki*(3-s.dlnk_dlnT);kri=ki*(-1-s.dlnk_dlnRho);
    kxi=-ki*s.dlnk_dX;kyi=-ki*s.dlnk_dY3;
  }
  const double km=scale_*m[0],k=(1-w[0])*ki+w[0]*km;
  const double kt=(1-w[0])*kti+w[0]*scale_*m[1]+w[1]*(km-ki);
  const double kr=(1-w[0])*kri+w[0]*scale_*m[2]+w[2]*(km-ki);
  const double kx=(1-w[0])*kxi+w[0]*scale_*m[2]*massX/mass+w[3]*(km-ki);
  const double ky=(1-w[0])*kyi+w[0]*scale_*m[2]*massY/mass;
  OpacityState out;
  out.kappa=factor/k;out.dlnk_dlnT=3-kt/k;out.dlnk_dlnRho=-1-kr/k;
  out.dlnk_dX=-kx/k;out.dlnk_dY3=-ky/k;
  // The trace-metal approximation has no analytic metal-composition slope.
  // Preserve the standard NaN convention so callers use a checked difference.
  return out;
}

std::optional<Opacity::DensityRange> MolecularHydrogenConduction::density_range(
    double T,const Composition& c) const {
  check(T,1,c);
  if(T>=1000)return source_.density_range(T,c);
  if(T>=100 && c.X[0]>=.999 && c.Z()<=1e-8)return Opacity::DensityRange{0,.18};
  return source_.density_range(T,c);
}
} // namespace ember

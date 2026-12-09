#include "ember/cold_helium_base.hpp"
#include "ember/ion_phase.hpp"
#include "ember/detail/ion_mixture.hpp"
#include "ember/detail/taylor3.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/detail/hhe_mixing.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include <cmath>
#include <iomanip>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace ember {
bool ion_mixture_phase_cold_interface=false;
bool thermal_heat_consistent_jacobian=false;
bool envelope_heat_column=false;
double cold_first_law_limit=1e-3;
namespace {
using J=detail::Taylor3<2>;   // variables: 0 = ln T, 1 = ln n_e

template<class T> T pow(const T& x,double p){return detail::exp(p*detail::log(x));}
// eos22.f writes many screening constants as default-real (single precision) literals; reproduce them exactly.
constexpr double sp(float x){return x;}

template<class J> using Plasma=detail::ioffe::Plasma<J>;
using detail::ioffe::plasma;
Plasma<J> plasma(double logT,double logne,double A,double Z) {
  return detail::ioffe::plasma(J::variable(logT,0),J::variable(logne,1),A,Z);
}

// LIQUBC quantum-liquid free energy per ion (kT), Baiko & Chugunov (2022) eqs. 33-34.
template<class J> J liqubc(const J& rsi,const J& tpt) {
  constexpr double P1=.351,P2=.294,P3=90.,EPS3=2e-3,BIG=33.;
  const auto ci1=P1*rsi/(P3+rsi);
  const std::array<J,3> ci{ci1,J(P2),detail::sqrt(1-ci1*ci1-P2*P2)};
  J f(0);
  for(const auto& c:ci) {
    const auto x=c*tpt;
    if(x.value()<EPS3)f=f+x*x/24.;
    else if(x.value()>BIG)f=f+x*.5-detail::log(x);
    else f=f+detail::log(1-detail::exp(-x))+x*.5-detail::log(x);
  }
  return f;
}
// HLfit12 (bcc) thermal free energy of the harmonic lattice per ion (kT), zero point excluded.
template<class J> J hlfit12(const J& eta) {
  // eta=T_p/T. Far below T_p the fit's own limit is the Debye law, f=-(1/C11) eta^-3 (exponential terms vanish).
  if(eta.value()>=1e5)return (-1/.0047770935)/(eta*eta*eta);
  if(!(eta.value()>1e-5))throw std::domain_error("ion phase: HLfit12 asymptotic regime not ported");
  constexpr double ALPHA=.265764,BETA=.334547,GAMMA=.932446,A1=.1839,A2=.593586,A3=.0054814,A4=5.01813e-4,
      A6=3.9247e-7,A8=5.8356e-11,B0=261.66,B2=7.07997,B4=.0409484,B5=.000397355,B6=5.11148e-5,B7=2.19749e-6,
      C9=.004757014,C11=.0047770935;
  const double B9=A6*C9,B11=A8*C11;
  const auto e2=eta*eta,e3=e2*eta,e4=e3*eta,e5=e4*eta,e6=e5*eta,e7=e6*eta,e8=e7*eta;
  const auto up=1+A1*eta+A2*e2+A3*e3+A4*e4+A6*e6+A8*e8;
  const auto dn=B0+B2*e2+B4*e4+B5*e5+B6*e6+B7*e7+e8*(B9*eta+B11*e3);
  return detail::log(1-detail::exp(-ALPHA*eta))+detail::log(1-detail::exp(-BETA*eta))
      +detail::log(1-detail::exp(-GAMMA*eta))-up/dn;
}
// ANHBC quantum anharmonic crystal free energy per ion (kT), Baiko & Chugunov (2022) eq. 15.
template<class J> J anhbc(const J& g,const J& tpt,bool reduced=false) {
  constexpr double A1CL=10.2,A2CL=248.,A3CL=2.03e5,A1Q=-.62/6.,A2Q=-.56,A3Q=2.35,A11=-10.,A12=6e-3;
  const double A13=-A1CL-A11,A14=(A1Q-A11*A12)/A13,A21=std::pow(-2*A2Q/A2CL,4./3);
  const auto q=g/tpt,t2=tpt*tpt,t4=t2*t2;
  const auto a1=A11/t2/(1+A12*t2)+A13/t2/(1+A14*t2)+A1Q;
  const auto root=detail::sqrt(detail::sqrt(1+A21*t4));
  // Analytic A2CL -> 0 limit retains A2Q. Directly zeroing the constant
  // above would divide by zero in A21. Baiko (2022), section 5.5, following
  // Medin & Cumming (2010), discusses this low-coupling extrapolation.
  const auto a2=reduced?J(A2Q):-A2CL*.5*(root/tpt)*(root/tpt)*(root/tpt);
  const auto a3=reduced?J(A3Q):-A3CL/3./t4+A3Q;
  const auto q2=q*q;
  return g*(a1/q2+a2/(q2*q)+a3/(q2*q2));
}
// FSCRsol8 electron-ion screening in the bcc crystal, per ion (kT).
template<class J> J fscr_solid(const Plasma<J>& p) {
  const double Z=std::max(p.Z,1.),ZLN=std::log(Z),Z13=std::cbrt(Z);
  constexpr double AP1=sp(1.1866f),AP2=sp(.684f),AP3=sp(17.9f),AP4=sp(41.5f),PX=sp(.205f),ENAT=sp(2.7182818285f);
  const auto xsr=p.x,x2=xsr*xsr;
  const double P1=sp(.00352f)*(1-AP1/std::pow(Z,sp(.267f))+sp(.27f)/Z);
  const double P2=1+sp(2.25f)/Z13*(1+AP2*std::pow(Z,5)+sp(.222f)*std::pow(Z,6))/(1+sp(.222f)*std::pow(Z,6));
  const auto finf=detail::sqrt(P2/x2+1)*(Z13*Z13*P1);
  const double R1=AP4/(1+ZLN),R2=sp(.395f)*ZLN+sp(.347f)/Z/std::sqrt(Z),R3=1/(1+ZLN*std::sqrt(ZLN)*sp(.01f)+sp(.097f)/(Z*Z));
  const auto q1=(R1+AP3*x2)/(1+R2*x2);
  J sup;
  if(p.tpt.value()<6/PX) {
    const auto y1=detail::exp(PX*p.tpt*PX*p.tpt);
    sup=detail::sqrt(detail::log(1+y1)/detail::log(ENAT-(ENAT-2)/y1));
  } else sup=PX*p.tpt;
  const auto gr3=pow(p.gami/sup,R3);
  return -p.gami*finf*(1+q1/gr3);
}
// Retain the conditional OCP melting curve while giving the
// proton crystal its fitted screening response. The alignment is a density-
// dependent, temperature-independent energy. It does not change branch Cv.
template<class J> J proton_crystal_screening_delta(const Plasma<J>& p) {
  if(p.rsi.value()<=180. || p.rsi.value()>=4000.)return J(0);
  // Degree-16 representation of the existing calibrated OCP melting curve,
  // r_s = 200--4000. Maximum sampled relative error 1.889e-4; no new phase data.
  constexpr std::array<double,17> c{196.059172516096,-27.457772993299461,14.572864106523102,-5.5938573064670472,2.1622397072059631,-1.4279897603487315,1.2739625756789577,-0.94394956232555172,0.46546894803952421,-0.08263467519932223,-0.07565821502840353,0.053079703087417975,0.019711727232911182,-0.056332744927269043,0.034661075260274274,-0.0031563948904119571,-0.019343417322156307};
  const auto x=2*(detail::log(p.rsi)-std::log(200.))/std::log(20.)-1;
  J b1(0),b2(0);
  for(int k=16;k>=1;--k){const auto b=2*x*b1-b2+c[k];b2=b1;b1=b;}
  const auto gm=x*b1-b2+c[0];
  auto anchor=p;anchor.gami=gm;anchor.tpt=gm/detail::sqrt(p.rsi/3);
  auto correction=fscr_solid(p)-detail::ioffe::fscr_liquid(p)
      -p.gami/gm*(fscr_solid(anchor)-detail::ioffe::fscr_liquid(anchor));
  const auto rise=[](const J& u){return u*u*u*u*(35+u*(-84+u*(70-20*u)));};
  if(p.rsi.value()<200.)correction=correction*rise((p.rsi-180.)/20.);
  if(p.rsi.value()>3500.)correction=correction*(1-rise((p.rsi-3500.)/500.));
  return correction;
}
template<class J> J liquid_f(const Plasma<J>& p,IonScreening s,double gstar=0) {
  const auto fid=detail::ioffe::ideal_ion(p);
  auto f=detail::ioffe::fition9_continued(p.gami,gstar)+fid+liqubc(p.rsi,p.tpt);
  if(s==IonScreening::fitted_screening)f=f+detail::ioffe::fscr_liquid(p);
  return f;
}
template<class J> J unshifted_solid_f(const Plasma<J>& p,IonScreening s,bool reduced_hydrogen=false,
    bool reduced_all=false) {
  constexpr double CM=.895929256,U1=.5113875;
  auto f=-CM*p.gami+hlfit12(p.tpt)+1.5*U1*p.tpt+anhbc(p.gami,p.tpt,reduced_all||(reduced_hydrogen&&p.Z==1.));
  if(s==IonScreening::fitted_screening)f=f+fscr_solid(p);
  return f;
}
// Conditional proton-crystal calibration. At r_s=200 the continued liquid and reduced
// crystal meet at Gamma=250 (Militzer & Graham's screened-proton point).
// The fourth-power density window is an explicit modeling choice.
// It and its first three derivatives vanish at r_s=500. The added physical
// energy is independent of temperature: no entropy or Cv is added to a branch.
template<class J> J solid_f(const Plasma<J>& p,IonScreening s,bool reduced_hydrogen=false,
    HydrogenFreezing freezing=HydrogenFreezing::off,bool reduced_all=false) {
  auto f=unshifted_solid_f(p,s,reduced_hydrogen,reduced_all);
  if(!(reduced_hydrogen && p.Z==1. && p.rsi.value()<500.) || freezing!=HydrogenFreezing::screened_rs200)return f;
  constexpr double e=4.80320471257e-10;
  const double hb=constants::h/(2*std::numbers::pi);
  const double HaK=constants::amu*e*e*e*e/(hb*hb*constants::kB);
  static const double shiftK=[] {
    constexpr double e=4.80320471257e-10;
    const double hb=constants::h/(2*std::numbers::pi);
    const double a=200*hb*hb/(constants::amu*e*e);
    const double ne=3/(4*std::numbers::pi*a*a*a),T=e*e/(a*constants::kB*250);
    const auto q=plasma(std::log(T),std::log(ne),1.,1.);
    return T*(liquid_f(q,IonScreening::ocp,200).value()
             -unshifted_solid_f(q,IonScreening::ocp,true).value());
  }();
  const auto x=(500-p.rsi)/300.;
  auto window=x*x*x*x;
  return f+shiftK/HaK*p.gami*p.rsi*window;
}
HelmholtzJet to_jet(const J& f,double A) {
  HelmholtzJet out{};
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[i][j]=constants::R_gas/A*f.derivative({i,j});
  return out;
}
} // namespace

HelmholtzJet ion_ocp_liquid_jet(double logT,double logne,double A,double Z,IonScreening s,double continuation_gamma) {
  return to_jet(liquid_f(plasma(logT,logne,A,Z),s,continuation_gamma),A);
}
HelmholtzJet ion_ocp_solid_jet(double logT,double logne,double A,double Z,IonScreening s,bool reduced_hydrogen,HydrogenFreezing freezing,bool reduced_all) {
  return to_jet(solid_f(plasma(logT,logne,A,Z),s,reduced_hydrogen,freezing,reduced_all),A);
}

HelmholtzJet proton_crystal_screening_delta(double lt,double ln) {
  return to_jet(proton_crystal_screening_delta(plasma(lt,ln,1.,1.)),1.);
}

std::array<HelmholtzJet,10> ion_phase_difference_jets(
    double T,double rho,const Composition& c,std::size_t channels,const IonPhaseOptions& o) {
  if(!(std::isfinite(T)&&T>0&&std::isfinite(rho)&&rho>0)||(channels!=1&&channels!=4&&channels!=10))
    throw std::domain_error("ion phase: invalid state or derivative request");
  if(!(o.width>0&&o.width<=.05)||!(o.max_non_helium>=0&&o.max_non_helium<.01))
    throw std::domain_error("ion phase: invalid options");
  if(c.basis!=AbundanceBasis::baryon_mass||c.metal_inventory!=MetalInventory::gs98||c[Species::H2]!=0)
    throw std::domain_error("ion phase: requires baryonic GS98 material after D mapping");
  const double non_helium=c.X[0]+c.X[1]+c.Z();
  if(!(non_helium<=o.max_non_helium)) {
    std::ostringstream m;m<<std::setprecision(4)<<"ion phase: pure-He reference outside composition domain (non-He4 "
      <<non_helium<<" > "<<o.max_non_helium<<"); a mixture phase treatment is required";
    throw std::domain_error(m.str());
  }
  auto evaluate=[&](double logT,double logne,double A,double Z)->HelmholtzJet {
    if(!(A==4&&Z==2))return HelmholtzJet{};   // no phase term for other species
    const auto p=plasma(logT,logne,A,Z);
    const double rsi=p.rsi.value(),tpt=p.tpt.value(),g=p.gami.value();
    if(rsi<500||rsi>1.2e5||tpt>helium_isotope_quantum_bound(4.,0.,false,g,o.crystal_quantum_extension)) {
      std::ostringstream m;m<<std::setprecision(4)<<"ion phase: outside Baiko-Chugunov fitted domain (R_S="<<rsi
        <<", Tp/T="<<tpt<<')';
      throw std::domain_error(m.str());
    }
    if(g<o.minimum_solid_gamma)return HelmholtzJet{};  // liquid only; spurious solid root excluded
    const auto fl=liquid_f(p,o.screening),fs=solid_f(p,o.screening);
    const auto d=(fs-fl)/o.width;   // soft minimum written relative to the liquid
    J delta;
    if(d.value()>=0)delta=-o.width*detail::log1p(detail::exp(-d));
    else delta=(fs-fl)-o.width*detail::log1p(detail::exp(d));
    // The cut at minimum_solid_gamma must be invisible: require negligible solid weight near it.
    if(g<o.minimum_solid_gamma+10&&d.value()<20)
      throw std::domain_error("ion phase: solid branch not negligible near the Gamma cut");
    return to_jet(delta,A);
  };
  return detail::common_density_ion_jets(T,rho,c,channels,evaluate);
}
namespace {
using J5=detail::Taylor3<5>;   // variables: ln T, ln rho, X_H, X_He3, Z (He4 is the remainder)
struct MixtureTerms {J5 D,W,phase_weight;double gamma_he;};
J5 rising(const J5& x,double lo,double hi) {
  if(x.value()<=lo)return J5(0);
  if(x.value()>=hi)return J5(1);
  const auto u=(x-lo)/(hi-lo);
  return u*u*u*(10+u*(-15+6*u));
}
// The forced H crystal fit has a spurious low-Gamma minimum. H/He material
// in this weakly coupled envelope window is liquid. Suppress its phase
// term using coupling and C2 composition joins, without an artificial
// temperature threshold. Differentiate the same potential throughout.
// The small surrounding tapers make derivatives continuous for trace H.
// Non-trace H outside the fully liquid window still encounters the phase guard.
// Optional (eos_warm_liquid_mixture_coupling): judge the warm liquid window by the mixture coupling
// Gamma_mix = Gamma_e <Z^{5/3}> (number-weighted over H, He3, He4) instead of the He-ion coupling at the
// mixture's electron density. Gamma_mix equals Gamma_He for He-only material and is smaller for H-rich
// mixtures. This is a bounded liquid approximation well above the liquidus,
// motivated by charge-ratio-two phase diagrams, not a mixture freezing rule.
// The default interval is130--140; the optional cold-interface interval is165--175.
// Neither selects an unsupported H-rich solid.
template<class T5> T5 mixture_charge_moment(const T5& x,const T5& y3,const T5& z) {
  const double z53=std::pow(2.,5./3);
  const T5 he4=1-x-y3-z,n=x+y3/3.+he4/4.;
  return (x+z53*(y3/3.+he4/4.))/n;
}
J5 warm_mixture_phase_weight(double T,double rho,const Composition& c,const MixturePhaseOptions& o,double gamma_he) {
  if(o.warm_liquid_mixture_coupling)
    gamma_he*=mixture_charge_moment(c.X[0],c.X[1],c.Z())/std::pow(2.,5./3);
  const double full=o.warm_liquid_mixture_coupling&&o.interface_liquid_window?165.:130.,none=full+10;
  if(o.trace_hydrogen==0 || c.X[0]<=.25*o.trace_hydrogen
      || rho>=6.5e3 || c.Z()>=2e-8 || gamma_he>=none)return J5(1);
  if(c.X[0]>=o.trace_hydrogen && rho<=6e3
      && c.Z()<=1e-8 && gamma_he<=full)return J5(0);
  const J5 lt=J5::variable(std::log(T),0),lr=J5::variable(std::log(rho),1);
  const J5 x=J5::variable(c.X[0],2),y3=J5::variable(c.X[1],3),z=J5::variable(c.Z(),4);
  const auto ye=x+(2./3)*y3+.5*(1-x-y3-z)+gs98_ion_moment(1)*z;
  const auto ln=lr+detail::log(ye/constants::amu);
  auto gamma=detail::ioffe::plasma(lt,ln,4.,2.).gami;
  if(o.warm_liquid_mixture_coupling)gamma=gamma*mixture_charge_moment(x,y3,z)/std::pow(2.,5./3);
  const auto liquid=rising(x,.25*o.trace_hydrogen,o.trace_hydrogen)
      *(1-rising(lr,std::log(6e3),std::log(6.5e3)))
      *(1-rising(gamma,full,none))*(1-rising(z,1e-8,2e-8));
  return 1-liquid;
}
J5 envelope_phase_weight(double T,double rho,const Composition& c,const MixturePhaseOptions& o,double gamma_he) {
  // Nearly pure pressure-ionized H is liquid well below the warm-mixture
  // temperature window. Its H coupling is below 80, far from freezing.
  // The surrounding C2 weights preserve potential derivatives at the edges;
  // source/ionization and quantum guards still apply independently.
  if(o.trace_hydrogen>0 && c.X[0]>.998 && T>4.5e4 && rho<1100 && c.Z()<2e-8) {
    const J5 lt=J5::variable(std::log(T),0),lr=J5::variable(std::log(rho),1);
    const J5 x=J5::variable(c.X[0],2),y3=J5::variable(c.X[1],3),z=J5::variable(c.Z(),4);
    const auto ye=x+(2./3)*y3+.5*(1-x-y3-z)+gs98_ion_moment(1)*z;
    const auto gh=detail::ioffe::plasma(lt,lr+detail::log(ye/constants::amu),1.,1.).gami;
    const auto liquid=rising(x,.998,.999)*rising(lt,std::log(4.5e4),std::log(5e4))
        *(1-rising(lr,std::log(1000.),std::log(1100.)))
        *(1-rising(gh,80.,90.))*(1-rising(z,1e-8,2e-8));
    if(liquid.value()==1)return J5(0);
    // The fractional edge remains subject to the ordinary phase guards.
    if(liquid.value()>0) {
      const auto warm=warm_mixture_phase_weight(T,rho,c,o,gamma_he);
      return (1-liquid)*warm;
    }
  }
  return warm_mixture_phase_weight(T,rho,c,o,gamma_he);
}
void check_mixture(double T,double rho,const Composition& c,std::size_t channels,const MixturePhaseOptions& o) {
  validate_proton_polarization(o.proton_polarization,o.hydrogen_freezing);
  if(!(o.liquid_continuation_gamma==0. || (std::isfinite(o.liquid_continuation_gamma)
      && o.liquid_continuation_gamma>=175. && o.liquid_continuation_gamma<=300.)))
    throw std::domain_error("mixture phase: invalid metal-liquid continuation");
  for(double x:c.X)if(!std::isfinite(x)||x<0)
    throw std::domain_error("mixture phase: invalid abundance");
  if(std::abs(c.sum()-1)>1e-8)
    throw std::domain_error("mixture phase: abundances do not sum to one");
  if(!(std::isfinite(T)&&T>0&&std::isfinite(rho)&&rho>0)||(channels!=1&&channels!=4&&channels!=10))
    throw std::domain_error("mixture phase: invalid state or derivative request");
  if(!(o.width>0&&o.width<=.05)||!(o.minimum_solid_gamma>=60)||!(o.trace_hydrogen>=0&&o.trace_hydrogen<=.01))
    throw std::domain_error("mixture phase: invalid options");
  if(c.basis!=AbundanceBasis::baryon_mass||c.metal_inventory!=MetalInventory::gs98||c[Species::H2]!=0)
    throw std::domain_error("mixture phase: requires baryonic GS98 material after D mapping");
}
MixtureTerms mixture_terms(double T,double rho,const Composition& c,const MixturePhaseOptions& o,
    bool evaluate_solid=false) {
  const J5 xh=J5::variable(c.X[0],2),x3=J5::variable(c.X[1],3),xz=J5::variable(c.Z(),4);
  const J5 x4=1-xh-x3-xz;
  const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+c.group_ion_moment(1)*c.Z();
  const double logT=std::log(T),logne=std::log(rho*Ye/constants::amu);
  const double gamma_he=detail::ioffe::plasma(logT,logne,4.,2.).gami;
  const J5 phase_weight=envelope_phase_weight(T,rho,c,o,gamma_he);
  J5 D(0);
  if(phase_weight.value()>0 && (gamma_he>=o.minimum_solid_gamma || evaluate_solid)) {
    for(const double A:{3.,4.}) {
      const auto p=detail::ioffe::plasma(logT,logne,A,2.);
      // Scope: He-rich deep solid only (trace hydrogen); H-rich/interface material keeps the fitted-theta refusal.
      const bool continued=o.crystal_continuation&&c.X[0]<=o.trace_hydrogen&&p.rsi>=500&&p.rsi<=1.2e5&&gamma_he>=400&&p.tpt<=o.continuation_theta_max;
      if(!continued&&!(ion_mixture_phase_cold_interface&&T<35000)&&(p.rsi<500||p.rsi>1.2e5||p.tpt>helium_isotope_quantum_bound(A,c.X[1],o.trace_quantum_extension,gamma_he,o.crystal_quantum_extension))) {
        std::ostringstream m;m<<std::setprecision(4)<<"mixture phase: He isotope outside Baiko-Chugunov fitted domain (R_S="
          <<p.rsi<<", Tp/T="<<p.tpt<<')';
        throw std::domain_error(m.str());
      }
    }
    // Each ion depends only on T and electron density. Apply the shared
    // mixture chain rule once, instead of differentiating every ion through
    // all five independent variables. The nonlinear minimum below still
    // differentiates the complete dimensional D/W, including its width.
    const auto d=detail::common_density_ion_jets(T,rho,c,10,[&](double lt,double ln,double A,double Z){
      const auto p=plasma(lt,ln,A,Z);
      const auto screening=ocp_proton_reference(o.proton_polarization)&&Z==1.?IonScreening::ocp:o.screening;
      auto difference=solid_f(p,screening,o.reduced_hydrogen_anharmonic,o.hydrogen_freezing)-liquid_f(p,screening,o.liquid_continuation_gamma);
      if(o.proton_polarization==ProtonPolarization::melting_matched && Z==1.)difference=difference+proton_crystal_screening_delta(p);
      return to_jet(difference,A);
    },true);
    for(std::size_t k=0;k<J5::count;++k) {
      const auto p=J5::layout.powers[k];
      const unsigned order=p[2]+p[3]+p[4];
      if(order>2)continue;  // no requested response uses three composition derivatives
      unsigned channel=0,factor=1;
      for(auto power:p)factor*=power==3?6:(power==2?2:1);
      if(order==1)for(unsigned a=0;a<3;++a)if(p[2+a])channel=1+a;
      if(order==2) {
        unsigned ch=4;
        for(unsigned a=0;a<3;++a)for(unsigned b=a;b<3;++b,++ch) {
          J5::Powers q{};++q[2+a];++q[2+b];
          if(q[2]==p[2]&&q[3]==p[3]&&q[4]==p[4])channel=ch;
        }
      }
      D.c[k]=d[channel][p[0]][p[1]]/factor;
    }
  }
  if(o.nonlinear_hhe_mixing && phase_weight.value()>0
      && (gamma_he>=o.minimum_solid_gamma || evaluate_solid)) {
    const auto correction=detail::hhe_mixing::corrections(T,rho,c);
    D=D+correction[1]-correction[0];
  }
  double metal_moment=0;
  for(std::size_t k=0;k<gs98_metals.size();++k)
    metal_moment+=c.metal_species_fraction(k)/gs98_metals[k].mass_number;
  const J5 W=(o.width*constants::R_gas)*(xh+x3/3.+x4/4.+metal_moment*xz);
  return {D,W,phase_weight,gamma_he};
}
}  // namespace

namespace {
// Deep-solid crystal continuation. Returns true when the state lies beyond the anchor (largest He-isotope theta above
// continuation_theta) and the anchor at the same density and composition, T_a = T*theta/continuation_theta, is a
// deep solid (Gamma_He >= 400) whose smooth minimum is solid-dominated (D/W <= -margin). Throws if beyond the anchor
// but the anchor is not verified (no silent liquid comparison beyond the fitted quantum domain).
bool crystal_continued(double T,double rho,const Composition& c,const MixturePhaseOptions& o) {
  // Scope first: only He-rich (trace-hydrogen) deep solid can be continued; outside it behaviour is unchanged
  // (returns false, never throws), so no otherwise admitted liquid/interface state can be rejected here.
  if(!o.crystal_continuation||!(c.X[0]<=o.trace_hydrogen))return false;
  const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+c.group_ion_moment(1)*c.Z();
  const double logne=std::log(rho*Ye/constants::amu);
  if(!(detail::ioffe::plasma(std::log(T),logne,4.,2.).gami>=400))return false;
  double theta=detail::ioffe::plasma(std::log(T),logne,4.,2.).tpt;
  if(c.X[1]>0)theta=std::max(theta,detail::ioffe::plasma(std::log(T),logne,3.,2.).tpt);
  if(!(theta>o.continuation_theta))return false;
  const double Ta=T*theta/o.continuation_theta;
  const auto a=mixture_terms(Ta,rho,c,o);
  if(!(a.gamma_he>=400))throw std::domain_error("mixture phase: crystal continuation anchor is not a deep solid (Gamma_He < 400)");
  const double y=a.D.value()/a.W.value();
  if(!(a.phase_weight.value()>0&&y<=-o.continuation_margin)) {
    std::ostringstream m;m<<std::setprecision(4)<<"mixture phase: crystal continuation anchor not solid-dominated (D/W="<<y<<')';
    throw std::domain_error(m.str());
  }
  return true;
}
}  // namespace

std::array<double,2> ion_mixture_phase_weight(double T,double rho,const Composition& c,const MixturePhaseOptions& o) {
  check_mixture(T,rho,c,1,o);
  const auto m=mixture_terms(T,rho,c,o);
  if(m.gamma_he<o.minimum_solid_gamma || m.phase_weight.value()==0)return {0.,INFINITY};
  if(crystal_continued(T,rho,c,o))return {m.phase_weight.value(),-INFINITY};   // crystal limit beyond the verified anchor
  const double y=m.D.value()/m.W.value();
  const double raw=y>=0?std::exp(-y)/(1+std::exp(-y)):1/(1+std::exp(y));
  const double w=m.phase_weight.value()*raw;
  return {w,m.phase_weight.value()==1?y:(w==0?INFINITY:std::log1p(-w)-std::log(w))};
}

std::array<double,6> ion_mixture_phase_weight_response(double T,double rho,const Composition& c,
    const MixturePhaseOptions& o) {
  check_mixture(T,rho,c,10,o);
  const auto m=mixture_terms(T,rho,c,o);
  std::array<double,6> out{};
  if(m.gamma_he<o.minimum_solid_gamma || m.phase_weight.value()==0)return out;
  if(crystal_continued(T,rho,c,o)) {   // raw solid weight 1: only the envelope phase weight varies
    out[0]=m.phase_weight.value();
    for(unsigned k=0;k<5;++k){J5::Powers p{};p[k]=1;out[1+k]=m.phase_weight.derivative(p);}
    return out;
  }
  const J5 y=m.D/m.W;
  const double e=std::exp(-std::abs(y.value()));
  out[0]=y.value()>=0?e/(1+e):1/(1+e);
  const double slope=-e/((1+e)*(1+e));
  const double raw=out[0];out[0]*=m.phase_weight.value();
  for(unsigned k=0;k<5;++k){J5::Powers p{};p[k]=1;
    out[1+k]=m.phase_weight.value()*slope*y.derivative(p)+raw*m.phase_weight.derivative(p);}
  return out;
}

std::array<HelmholtzJet,10> ion_mixture_phase_difference_jets(
    double T,double rho,const Composition& c,std::size_t channels,const MixturePhaseOptions& o) {
  check_mixture(T,rho,c,channels,o);
  const auto m=mixture_terms(T,rho,c,o);
  std::array<HelmholtzJet,10> out{};
  if(m.gamma_he<o.minimum_solid_gamma || m.phase_weight.value()==0)return out;   // liquid; the forced-solid formula re-crosses spuriously below
  const J5 y=m.D/m.W;
  // Check the omitted branch at the actual cut, at fixed density and composition.
  // Its physical tail can grow above that cut: requiring y > 20 throughout
  // the next ten units of Gamma rejects continuous cooling before freezing.
  if(m.gamma_he<o.minimum_solid_gamma+10) {
    const auto cut=mixture_terms(T*m.gamma_he/o.minimum_solid_gamma,rho,c,o,true);
    if(cut.D.value()/cut.W.value()<20)
      throw std::domain_error("mixture phase: solid weight not negligible at the helium Gamma cut");
  }
  const bool continued=crystal_continued(T,rho,c,o);
  const J5 g=y.value()>=0?-detail::log1p(detail::exp(-y)):y-detail::log1p(detail::exp(y));
  // Beyond the verified anchor the phase term is the crystal limit W*y = D (one potential, all derivatives exact).
  const J5 f=continued?m.phase_weight*m.D:m.phase_weight*m.W*g;
  bool small_interface_tail=false;
  if(o.interface_liquid_window && c.Z()<=1e-8 && rho<=6e3 && y.value()>=12) {
    // A smooth phase minimum has an exponentially small solid tail in a
    // liquid. Bound its actual free energy and every first/second response,
    // rather than refusing solely on the unsuppressed phase weight. This
    // does not admit appreciable H-rich freezing or alter the potential.
    const double limit=1e-4*constants::R_gas*c.mu_ions_inv();
    small_interface_tail=std::isfinite(f.value()) && std::abs(f.value())<=limit;
    for(unsigned a=0;a<5;++a) {
      J5::Powers p{};++p[a];
      const double first=f.derivative(p);
      small_interface_tail &= std::isfinite(first) && std::abs(first)<=limit;
      for(unsigned b=a;b<5;++b) {
        auto q=p;++q[b];const double second=f.derivative(q);
        small_interface_tail &= std::isfinite(second) && std::abs(second)<=limit;
      }
    }
  }
  if(c.X[0]>o.trace_hydrogen
      && !(hydrogen_freezing_enabled(o.hydrogen_freezing)&&c.X[0]>=.985)
      && y.value()<20&&!small_interface_tail
      // Cold interface closure: face-mean compositions between H layer and He-rich cells carry this
      // weight only for mobility, and the node EOS there uses the interface soft-min.
      && !(ion_mixture_phase_cold_interface && T<35000)) {
    std::ostringstream s;s<<std::setprecision(4)<<"mixture phase: hydrogen "<<c.X[0]
      <<" beyond the trace limit where the solid solution is not negligible (D/W="<<y.value()<<')';
    throw std::domain_error(s.str());
  }
  using P=J5::Powers;
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[0][i][j]=f.derivative(P{i,j,0,0,0});
  if(channels>1)for(unsigned a=0;a<3;++a)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j) {
    P p{i,j,0,0,0};p[2+a]=1;out[1+a][i][j]=f.derivative(p);
  }
  if(channels>4){unsigned ch=4;
    for(unsigned a=0;a<3;++a)for(unsigned b=a;b<3;++b,++ch)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j) {
      P p{i,j,0,0,0};++p[2+a];++p[2+b];out[ch][i][j]=f.derivative(p);
    }}
  return out;
}
} // namespace ember

#include <cstdlib>
#include <cstdio>
#include "ember/cold_helium_base.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/detail/hhe_mixing.hpp"
#include "ember/detail/degenerate_electrons.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/detail/ion_mixture.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/ion_phase.hpp"
#include "ember/separated_ion_phase.hpp"
#include <cmath>
#include <iomanip>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace ember {
namespace {bool cold_hydrogen_layer(double T,double rho,const Composition& c,double& u);}
namespace {
using K=detail::Taylor3<2>;
namespace io=detail::ioffe;
constexpr double pi=std::numbers::pi;
constexpr double me=9.1093837015e-28,clight=2.99792458e10,hbar=1.054571817e-27;

// Comparison phases can enrich dilute metals while the bulk stays metal-poor.
double trace_metal_limit(const ColdHeliumOptions& o) {
  return o.phase_model_branch?hhe_comparison_maximum_metals:hhe_envelope_maximum_metals;
}

[[noreturn]] void fail(const std::string& m){throw std::domain_error("cold He base: "+m);}

// Every domain limit of the base, in scalar arithmetic (cheap; shared by evaluation and validation).
void check_domain(double T,double rho,const Composition& c,std::size_t channels,const ColdHeliumOptions& o) {
  validate_proton_polarization(o.hhe_proton_polarization,o.hydrogen_freezing);
  if(!(std::isfinite(T)&&T>0&&std::isfinite(rho)&&rho>0)||(channels!=1&&channels!=4&&channels!=10))
    fail("invalid state or derivative request");
  if(!(o.liquid_continuation_gamma==0. || (std::isfinite(o.liquid_continuation_gamma)
      && o.liquid_continuation_gamma>=175. && o.liquid_continuation_gamma<=300.)))
    fail("metal-liquid continuation must be zero or between Gamma 175 and 300");
  if(o.separated_core_phase && o.liquid_continuation_gamma!=200.)
    fail("separated core phases require the matching Gamma-200 liquid reference");
  if(o.interface_liquid_window&&!o.warm_liquid_mixture_coupling)fail("interface liquid window requires the mixture coupling");
  if(!(std::isfinite(o.interface_latent_scale)&&o.interface_latent_scale>=0&&o.interface_latent_scale<=1)
      ||(o.interface_latent_scale>0&&!o.interface_liquid_window))
    fail("interface latent scale must be between 0 and 1 and requires the interface liquid window");
  if(o.cold_trace_hydrogen&&!o.trace_quantum_extension)fail("cold trace hydrogen requires the trace quantum extension");
  if(o.dilute_hydrogen_band&&!o.cold_trace_hydrogen)fail("dilute hydrogen band requires cold trace hydrogen");
  if(o.proton_exchange_extension&&!o.bc22_proton_extension)fail("proton exchange extension requires the BC22 proton extension");
  if(!(std::isfinite(o.proton_exchange_scale)&&o.proton_exchange_scale>=0&&o.proton_exchange_scale<=1))
    fail("proton exchange scale must be between 0 and 1");
  if(c.basis!=AbundanceBasis::baryon_mass||c.metal_inventory!=MetalInventory::gs98||c[Species::H2]!=0)
    fail("requires baryonic GS98 material after D mapping");
  for(double fraction:c.X)
    if(!std::isfinite(fraction)||fraction<0)fail("invalid mass fraction");
  if(std::abs(c.sum()-1)>1e-8)fail("mass fractions do not sum to one");
  if(!(c.X[0]<=o.max_mixture_hydrogen&&c.Z()<=o.max_mixture_metals))
    fail("liquid mixture limited to He-dominated material (X and Z limits)");
  if(!(rho>=o.minimum_density))fail("density below the assessed He pressure-ionization floor");
  const double X=c.X[0],Y3=c.X[1],Zm=c.Z(),X4=1-X-Y3-Zm;
  const double logne=std::log(rho)+std::log(X+(2./3)*Y3+.5*X4+gs98_ion_moment(1)*Zm)-std::log(constants::amu);
  const double x=(hbar/(me*clight))*std::cbrt(3*pi*pi)*std::exp(logne/3);
  const double eF=me*clight*clight*(std::sqrt(1+x*x)-1);
  if(!(constants::kB*T/eF<=o.maximum_electron_temperature_ratio))fail("electrons not degenerate enough for the Sommerfeld form");
  bool crystal_beyond=false;
  for(const double A:{3.,4.}){const auto p=io::plasma(std::log(T),logne,A,2.);
    if(!(p.rsi>=500&&p.rsi<=1.2e5&&p.tpt<=helium_isotope_quantum_bound(A,Y3,o.trace_quantum_extension,p.gami,o.crystal_quantum_extension))) {
      // Deep-solid crystal continuation: admitted only as a solid-dominated state, verified below by the phase minimum.
      if(o.crystal_continuation&&p.rsi>=500&&p.rsi<=1.2e5&&p.gami>=400&&p.tpt<=o.continuation_theta_max)crystal_beyond=true;
      else if(!(ion_mixture_phase_cold_interface&&T<35000))fail("He isotope outside the Baiko-Chugunov fitted quantum domain");}}
  const double ultratrace=(c.Z()<=trace_metal_limit(o))?o.ultratrace_hydrogen:std::min(o.ultratrace_hydrogen,1e-6);
  double hydrogen_limit=(o.mixture_phase||o.phase_model_branch)&&X<=ultratrace?
      trace_hydrogen_quantum_bound(o.maximum_ultratrace_hydrogen_quantum,X,Zm,o.trace_quantum_extension,
          o.cold_trace_hydrogen,trace_metal_limit(o),o.dilute_hydrogen_band):
      (X<=o.trace_hydrogen?dilute_hydrogen_band_bound(o.maximum_trace_hydrogen_quantum,X,Zm,
          o.dilute_hydrogen_band&&(o.mixture_phase||o.phase_model_branch),trace_metal_limit(o)):o.maximum_hydrogen_quantum);
  const auto hydrogen=io::plasma(std::log(T),logne,1.,1.);
  // The full BC22 liquid fit is extrapolated for protons below its fitted
  // density range. Restrict ordinary-H extensions to the assessed low-metal
  // mixture, away from its small-rs/high-Gamma artifact and ion degeneracy.
  if(hydrogen_limit>4. && hydrogen.tpt>4.) {
    const double wavelength=std::sqrt(2*pi*hbar*hbar/(constants::amu*constants::kB*T));
    const double exchange=.5*rho*X/constants::amu*std::pow(wavelength,3);
    const bool ext=o.bc22_proton_extension;
    const bool covered=Zm<=trace_metal_limit(o)
        &&proton_liquid_domain(hydrogen.rsi,hydrogen.gami,exchange,ext,o.proton_exchange_extension,o.hydrogen_freezing);
    if(X>o.trace_hydrogen&&!covered)hydrogen_limit=4.;
    if(ext&&covered)hydrogen_limit=std::max(hydrogen_limit,proton_liquid_quantum_ceiling(o.proton_exchange_extension,o.hydrogen_freezing));
  }
  std::string beyond;
  if((X>0||channels>1) && !(hydrogen.tpt<=hydrogen_limit)) {
    std::ostringstream message;
    message<<std::setprecision(4)<<"hydrogen quantum parameter beyond the production limit"
        <<" (T="<<T<<", rho="<<rho<<", X="<<X<<", theta_H="<<hydrogen.tpt
        <<", xi_H="<<(.5*rho*X/constants::amu*std::pow(2*pi*hbar*hbar/(constants::amu*constants::kB*T),1.5))
        <<", rs_H="<<hydrogen.rsi<<", Gamma_H="<<hydrogen.gami
        <<", Z="<<Zm<<')';
    beyond=message.str();
    if(!(o.separated_core_phase&&o.core_helium_width>0&&X<=1e-5)&&!(ion_mixture_phase_cold_interface&&T<35000)&&!(o.deep_solid&&o.mixture_phase&&X<=o.trace_hydrogen))fail(beyond);
  }
  {   // helium host coupling; the trace-metal mean coupling is not a phase criterion (docs/DENSE_EOS.md)
    const double rs=std::exp((std::log(3/(4*pi))-logne)/3)/io::bohr;
    const double gamma=io::hartree_k/(rs*T)*std::pow(2.,5./3);
    if(o.mixture_phase) {
      // Optional (warm_liquid_mixture_coupling): a non-trace H/He mixture inside the warm liquid window,
      // judged by the mixture coupling Gamma_mix = Gamma_e <Z^5/3> <= 140, is liquid; its He component is
      // the C2-continued He OCP liquid branch, admitted to the configured equilibrium liquid limit.
      double helium_limit=o.max_phase_helium_gamma;
      if(o.warm_liquid_mixture_coupling && X>o.trace_hydrogen && Zm<=trace_metal_limit(o) && rho<=6e3) {
        const double n=X+Y3/3+X4/4,moment=(X+std::pow(2.,5./3)*(Y3/3+X4/4))/n;
        if(gamma*moment/std::pow(2.,5./3)<=(o.interface_liquid_window?(hydrogen_freezing_enabled(o.hydrogen_freezing)?320.:175.):140.))helium_limit=std::max(helium_limit,o.phase_liquid_gamma);
      }
      if(!(gamma<=helium_limit)&&beyond.empty())beyond="helium coupling beyond the fitted liquid and solid branches";
    } else if(!(gamma<=o.max_helium_gamma)) {
      if(o.separated_core_phase&&o.core_helium_width>0&&beyond.empty())beyond="cold separated crystal core";
      else if(!(o.separated_core_phase&&o.core_helium_width>0)&&!(ion_mixture_phase_cold_interface&&T<35000))fail("helium coupling beyond the assessed liquid range; phase unsupported");
    }
  }
  if(crystal_beyond&&beyond.empty())beyond="He isotope beyond the fitted quantum domain (crystal continuation)";
  if(beyond.empty())return;
  // Cold crystal core: the He and metal liquid references cancel against the crystal terms; only
  // the liquid fit of trace H (X<=1e-5) and the He solute is extrapolated, with that small weight.
  if(o.separated_core_phase&&o.core_helium_width>0&&X<=1e-5)return;
  // Cold H/He interface closure: fits extrapolated in a few cells of small mass (see REPORT).
  if(ion_mixture_phase_cold_interface&&T<35000&&(X<.985||!o.mixture_phase||beyond.rfind("helium",0)==0))return;
  const bool cold_hydrogen_solid=ion_mixture_phase_cold_interface&&T<35000&&o.mixture_phase&&X>=.985;
  if(!(o.deep_solid&&o.mixture_phase&&(X<=o.trace_hydrogen||cold_hydrogen_solid)))fail(beyond);
  MixturePhaseOptions p;p.proton_polarization=o.hhe_proton_polarization;p.liquid_continuation_gamma=o.liquid_continuation_gamma;
  p.trace_quantum_extension=o.trace_quantum_extension;
  p.crystal_quantum_extension=o.crystal_quantum_extension;p.warm_liquid_mixture_coupling=o.warm_liquid_mixture_coupling;p.interface_liquid_window=o.interface_liquid_window;
  p.reduced_hydrogen_anharmonic=o.reduced_hydrogen_anharmonic;
  p.hydrogen_freezing=o.hydrogen_freezing;
  p.nonlinear_hhe_mixing=o.nonlinear_hhe_mixing;
  p.crystal_continuation=o.crystal_continuation;p.continuation_theta=o.continuation_theta;p.continuation_margin=o.continuation_margin;p.continuation_theta_max=o.continuation_theta_max;
  p.width=o.phase_width;p.minimum_solid_gamma=o.minimum_solid_gamma;p.trace_hydrogen=o.trace_hydrogen;
  if(!(ion_mixture_phase_weight(T,rho,c,p)[1]<=-16))
    fail(beyond+" (liquid contribution is not negligible)");
}
std::array<K,2> electron_parts(const K& lt,const K& ln) {

    const K n=exp(ln),x=(hbar/(me*clight))*std::cbrt(3*pi*pi)*exp(ln/3),root=sqrt(1+x*x);
    const K e_kin=n*(me*clight*clight)*detail::degenerate_electron_energy(x);
    const K g=(x*me*clight)*(me*clight*clight)*root/(pi*pi*std::pow(hbar,3)*clight*clight);
    const K kT=constants::kB*exp(lt);
    const K rs=exp((std::log(3/(4*pi))-ln)/3)/io::bohr;
    return {constants::R_gas*(e_kin-(pi*pi/6)*g*kT*kT)/(kT*n),
            constants::R_gas*io::excor7(rs,io::hartree_k/rs*exp(-lt))};
}
void check_join(const ColdHeliumOptions& o) {
  if(!(o.alignment_entropy_fade==0 || (std::isfinite(o.alignment_entropy_fade) && o.alignment_entropy_fade>=.25 && o.alignment_entropy_fade<=3)))
    fail("alignment entropy fade must be 0 or between 0.25 and 3 decades");
  if(!(o.join_cold>0&&o.join_hot>o.join_cold*1.05&&std::isfinite(o.join_hot)))fail("invalid join window");
  if(!(o.minimum_density>0&&o.density_join_full>o.minimum_density&&std::isfinite(o.density_join_full)))
    fail("invalid density join interval");
  if(!(o.hydrogen_join_full>=0&&o.hydrogen_join_zero>o.hydrogen_join_full&&o.hydrogen_join_zero<=o.max_mixture_hydrogen))
    fail("invalid hydrogen join interval");
}
// Quintic C2 smoothstep, 1 at lo and 0 at hi, with its first three derivatives in x.
std::array<double,4> falling(double x,double lo,double hi,bool c3=false) {
  if(x<=lo)return {1,0,0,0};
  if(x>=hi)return {0,0,0,0};
  const double h=hi-lo,u=(x-lo)/h;
  if(c3)return {1-u*u*u*u*(35+u*(-84+u*(70-20*u))),
      -140*u*u*u*(1-u)*(1-u)*(1-u)/h,
      -420*u*u*(1-u)*(1-u)*(1-2*u)/(h*h),
      -840*u*(1-u)*(1-5*u+5*u*u)/(h*h*h)};
  return {1-u*u*u*(10+u*(-15+6*u)),-30*u*u*(1-u)*(1-u)/h,-60*u*(1-u)*(1-2*u)/(h*h),-60*(1-6*u+6*u*u)/(h*h*h)};
}
std::array<double,4> density_weight(double rho,const ColdHeliumOptions& o) {
  if(!(rho>0&&std::isfinite(rho)))fail("invalid density");
  auto w=falling(std::log(rho),std::log(o.minimum_density),std::log(o.density_join_full),o.third_derivative_join);
  w[0]=1-w[0];for(unsigned k=1;k<4;++k)w[k]=-w[k];
  return w;
}
ColdHeliumOptions transition_options(const ColdHeliumOptions& source) {
  auto o=source;
  // The entropy-alignment fade applies only to the core join (cold anchor join_cold); the dense H/He
  // transition and the H layer (derived from these options) keep their full alignment.
  o.alignment_entropy_fade=0;
  o.dense_transition=false;
  // Retain the caller's phase potential through the density overlap. Turning
  // it off here forces helium to remain liquid where the interior freezes.
  // The phase model independently excludes unsupported H-rich crystals.
  o.max_mixture_hydrogen=1.;o.hydrogen_join_full=.99;o.hydrogen_join_zero=1.;
  o.minimum_density=300.;o.join_cold=2e5;o.join_hot=3e5;
  o.maximum_hydrogen_quantum=source.maximum_hydrogen_quantum;
  // The dilute-H potential and its assessed range are shared with the He
  // interior. Resetting that limit creates a coverage hole where the two
  // density joins overlap, even though both use the same quantum term.
  o.maximum_trace_hydrogen_quantum=source.maximum_trace_hydrogen_quantum;
  return o;
}
} // namespace

double dense_hhe_transition_weight(double T,double rho) {
  if(!(T>0&&rho>0&&std::isfinite(T)&&std::isfinite(rho)))fail("invalid H/He transition state");
  return falling(std::log(T),std::log(2e5),std::log(3e5))[0]
      *(1-falling(std::log(rho),std::log(300.),std::log(600.))[0]);
}
void dense_hhe_transition_validate(double T,double rho,const Composition& c,const ColdHeliumOptions& source) {
  // Pressure ionization at these densities is independent of the former
  // temperature floor. Quantum, degeneracy and liquid-coupling limits below
  // still determine whether the material potential is supported.
  if(!(rho<=6e3&&(c.Z()<=trace_metal_limit(source)))) {
    std::ostringstream message;
    message<<std::setprecision(4)<<"outside assessed dense H/He transition range"
        <<" (T="<<T<<", rho="<<rho<<", X="<<c.X[0]
        <<", Y3="<<c.X[1]<<", Z="<<c.Z()<<')';
    fail(message.str());
  }
  const auto o=transition_options(source);
  for(double t:{T,o.join_cold,o.join_hot})cold_helium_validate(t,rho,c,o);
}
std::array<HelmholtzJet,10> dense_hhe_transition_jets(const ColdHeliumTable& table,double T,double rho,
    const Composition& c,std::size_t channels,const ColdHeliumOptions& source) {
  const double w=dense_hhe_transition_weight(T,rho);
  if(w==0)return table(T,rho,c,channels);
  dense_hhe_transition_validate(T,rho,c,source);
  const auto o=transition_options(source);
  auto base=cold_helium_material_jets(T,rho,c,channels,o);
  const auto alignment=cold_helium_alignment_jets(table,T,rho,c,channels,o);
  for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
    base[k][i][j]+=alignment[k][i][j];
  if(w==1)return base;
  const auto old=table(T,rho,c,channels);
  const auto wt=falling(std::log(T),std::log(o.join_cold),std::log(o.join_hot),o.third_derivative_join);
  auto wr=falling(std::log(rho),std::log(300.),std::log(600.));
  wr[0]=1-wr[0];for(unsigned k=1;k<4;++k)wr[k]=-wr[k];
  constexpr unsigned binomial[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  auto result=old;
  for(std::size_t k=0;k<channels;++k) {
    const unsigned order=k==0?0:(k<4?1:2);
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j+order<=3;++j)
      for(unsigned a=0;a<=i;++a)for(unsigned b=0;b<=j;++b)
        result[k][i][j]+=binomial[i][a]*binomial[j][b]*wt[a]*wr[b]
            *(base[k][i-a][j-b]-old[k][i-a][j-b]);
  }
  return result;
}

namespace {
ColdHeliumOptions layer_options(const ColdHeliumOptions& source) {
  auto o=transition_options(source);
  o.hydrogen_layer=false;
  o.minimum_density=source.hydrogen_layer_rho_zero;
  o.join_cold=source.hydrogen_layer_cold;o.join_hot=source.hydrogen_layer_hot;
  return o;
}
}
double hydrogen_layer_weight(double T,double rho,const ColdHeliumOptions& o) {
  if(!(T>0&&rho>0&&std::isfinite(T)&&std::isfinite(rho)))fail("invalid H-layer state");
  if(!(o.hydrogen_layer_cold>0 && o.hydrogen_layer_hot>o.hydrogen_layer_cold*1.05 && o.hydrogen_layer_rho_zero>0
      && o.hydrogen_layer_rho_full>o.hydrogen_layer_rho_zero && o.hydrogen_layer_hot<=2e5))fail("invalid H-layer join");
  // Where the dense transition already supplies the same analytic liquid at full weight, re-alignment
  // reproduces it exactly; the layer is bypassed so its admission limits never apply there.
  if(o.dense_transition && dense_hhe_transition_weight(T,rho)==1)return 0;
  return falling(std::log(T),std::log(o.hydrogen_layer_cold),std::log(o.hydrogen_layer_hot))[0]
      *(1-falling(std::log(rho),std::log(o.hydrogen_layer_rho_zero),std::log(o.hydrogen_layer_rho_full))[0]);
}
void hydrogen_layer_validate(double T,double rho,const Composition& c,const ColdHeliumOptions& source) {
  // The colder extension covers the nearly pure-H outer layer only. Here
  // protons remain liquid and lie inside the BC22 fitted density range;
  // electron degeneracy strengthens as T falls. Keep the warmer composition
  // and density limits elsewhere, along with all source and quantum checks.
  if(T<1.4e4 && !(c.X[0]>=.999 && rho>=20. && rho<=(hydrogen_freezing_enabled(source.hydrogen_freezing)?6000.:100.)))
    fail("below 14 kK the H layer requires X>=0.999 and the selected hydrogen density domain");
  // Below 300 g/cm3 (outside the dense transition's assessed He pressure ionization) only hydrogen-dominated
  // material is admitted: He (<=1.5% by mass, <=0.75% of the electrons) is treated as fully ionized there.
  if(!(rho<=6e3&&(c.Z()<=trace_metal_limit(source))&&T>=source.hydrogen_layer_min_T&&(rho>=300.||c.X[0]>=.985))) {
    std::ostringstream message;
    message<<std::setprecision(4)<<"outside assessed pressure-ionized H-layer range"
        <<" (T="<<T<<", rho="<<rho<<", X="<<c.X[0]<<", Y3="<<c.X[1]<<", Z="<<c.Z()<<')';
    fail(message.str());
  }
  const auto o=layer_options(source);
  for(double t:{T,o.join_cold,o.join_hot})cold_helium_validate(t,rho,c,o);
}
std::array<HelmholtzJet,10> hydrogen_layer_jets(const ColdHeliumTable& table,double T,double rho,
    const Composition& c,std::size_t channels,const ColdHeliumOptions& source) {
  const double w=hydrogen_layer_weight(T,rho,source);
  if(w==0)return table(T,rho,c,channels);
  hydrogen_layer_validate(T,rho,c,source);
  const auto o=layer_options(source);
  auto base=cold_helium_material_jets(T,rho,c,channels,o);
  const auto alignment=cold_helium_alignment_jets(table,T,rho,c,channels,o);
  for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
    base[k][i][j]+=alignment[k][i][j];
  if(w==1)return base;
  const auto old=table(T,rho,c,channels);
  const auto wt=falling(std::log(T),std::log(o.join_cold),std::log(o.join_hot),o.third_derivative_join);
  auto wr=falling(std::log(rho),std::log(source.hydrogen_layer_rho_zero),std::log(source.hydrogen_layer_rho_full));
  wr[0]=1-wr[0];for(unsigned k=1;k<4;++k)wr[k]=-wr[k];
  constexpr unsigned binomial[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  auto result=old;
  for(std::size_t k=0;k<channels;++k) {
    const unsigned order=k==0?0:(k<4?1:2);
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j+order<=3;++j)
      for(unsigned a=0;a<=i;++a)for(unsigned b=0;b<=j;++b)
        result[k][i][j]+=binomial[i][a]*binomial[j][b]*wt[a]*wr[b]
            *(base[k][i-a][j-b]-old[k][i-a][j-b]);
  }
  return result;
}

ColdHeliumOptions enriched_core_options(const ColdHeliumOptions& source) {
  auto o=source;o.enriched_core=false;o.third_derivative_join=true;
  o.max_mixture_metals=.9;o.join_cold=3e6;o.join_hot=5e6;
  o.minimum_density=3e4;o.density_join_full=3.5e4;
  o.dense_transition=false;o.hydrogen_layer=false;
  if(o.separated_core_phase) {
    // Keep the metal-enriched freezing region inside one phase description.
    // The former 30000--35000 overlap crossed the different freezing curves
    // of the envelope and separated phases, producing negative thermal
    // expansion from the density derivative of their weighted free energy.
    o.minimum_density=2e4;o.density_join_full=3e4;
    // The liquid is a reference branch, subtracted by the phase correction.
    // The separate component supplies its own bounded phase domain.
    o.mixture_phase=false;o.phase_model_branch=true;o.max_helium_gamma=600;
  }
  return o;
}
void enriched_core_validate(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  if(cold_helium_join_weight(T,rho,c,o)>0) {
    if(T<enriched_core_temperature_floor(o))
      fail(o.separated_core_phase?"separated enriched core requires T >= 0.1 MK":
          "enriched-core liquid approximation requires T >= 0.8 MK; colder mixture not yet assessed");
    if(o.separated_core_phase)validate_separated_ion_phase(T,rho,c);
    cold_helium_validate(T,rho,c,o);
  }
}

// Cold hydrogen layer: where theta_H=Tp/T of nearly pure H exceeds 25 (well inside its crystal), the
// energy is one crystal: all ions in the harmonic/zero-point/anharmonic OCP solid plus degenerate
// electrons. No liquid fit is extrapolated and subtracted, which gave spurious cv->0 near theta_H=35.
// C2 weight in ln theta_H across 25--30, with its T and rho derivatives (composition held).
namespace {
thread_local bool cold_hydrogen_inner=false;
bool cold_hydrogen_layer(double T,double rho,const Composition& c,double& u) {
  if(!(ion_mixture_phase_cold_interface&&T<35000&&c.X[0]>=.985))return false;
  const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+gs98_ion_moment(1)*c.Z();
  u=std::log(io::plasma(std::log(T),std::log(rho*Ye/constants::amu),1.,1.).tpt);
  return u>std::log(25.);
}
}
std::array<HelmholtzJet,10> cold_helium_material_jets(double T,double rho,const Composition& c,std::size_t channels,
    const ColdHeliumOptions& o) {
  double cold_u=0;
  if(false && !cold_hydrogen_inner && cold_hydrogen_layer(T,rho,c,cold_u)) {  // crystal branch retired
    const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+gs98_ion_moment(1)*c.Z();
    const K lt=K::variable(std::log(T),0),ln=K::variable(std::log(rho*Ye/constants::amu),1);
    const auto electrons=electron_parts(lt,ln);const K E=electrons[0]+electrons[1];
    auto crystal=detail::common_density_ion_jets(T,rho,c,channels,[&](double a,double b,double A,double Z) {
      auto f=ion_ocp_solid_jet(a,b,A,Z,ocp_proton_reference(o.hhe_proton_polarization)&&Z==1.?IonScreening::ocp:IonScreening::fitted_screening,
          o.reduced_hydrogen_anharmonic,o.hydrogen_freezing);
      HelmholtzJet out{};
      for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[i][j]=f[i][j]+(Z/A)*E.derivative({i,j});
      return out;
    });
    const double lo=std::log(25.),hi=std::log(30.),v=(cold_u-lo)/(hi-lo);
    if(v>=1)return crystal;
    // weight and its derivatives in u, then in lnT (d u/dlnT=-1) and lnrho (d u/dlnrho=1/2)
    const double h=hi-lo,w0=v*v*v*(10+v*(-15+6*v)),w1=30*v*v*(1-v)*(1-v)/h,
        w2=60*v*(1-v)*(1-2*v)/(h*h),w3=60*(1-6*v+6*v*v)/(h*h*h);
    const double wu[4]{w0,w1,w2,w3};
    cold_hydrogen_inner=true;
    std::array<HelmholtzJet,10> liquid;
    try{liquid=cold_helium_material_jets(T,rho,c,channels,o);}catch(...){cold_hydrogen_inner=false;throw;}
    cold_hydrogen_inner=false;
    constexpr double binomial[4][4]{{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
    std::array<HelmholtzJet,10> out=liquid;
    for(std::size_t k=0;k<channels;++k) {
      const unsigned order=k==0?0:(k<4?1:2);
      for(unsigned i=0;i+order<=3;++i)for(unsigned j=0;i+j+order<=3;++j){
        double sum=liquid[k][i][j];
        for(unsigned a=0;a<=i;++a)for(unsigned b=0;b<=j;++b)
          sum+=binomial[i][a]*binomial[j][b]*wu[a+b]*std::pow(-1.,a)*std::pow(.5,b)*(crystal[k][i-a][j-b]-liquid[k][i-a][j-b]);
        out[k][i][j]=sum;
      }
    }
    return out;
  }
  check_domain(T,rho,c,channels,o);
  const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+gs98_ion_moment(1)*c.Z();
  const K lt=K::variable(std::log(T),0),ln=K::variable(std::log(rho*Ye/constants::amu),1);
  const auto electrons=electron_parts(lt,ln);
  const K E=electrons[0]+electrons[1];
  auto out=detail::common_density_ion_jets(T,rho,c,channels,[&](double,double,double A,double Z) {
    // Ion free energy per mass (no electrons) as a jet in (ln T, ln n_e) about the given point.
    const auto as_K=[&](const HelmholtzJet& h,const K& t,const K& n) {
      const K dt=t-t.value(),dn=n-n.value();
      return h[0][0]+dt*(h[1][0]+dt*(h[2][0]/2+dt*(h[3][0]/6)))+dn*(h[0][1]+dt*(h[1][1]+dt*(h[2][1]/2))+dn*(h[0][2]/2+dt*(h[1][2]/2)+dn*(h[0][3]/6)));
    };
    // Cold closure: use for protons the same liquid potential as the phase difference, so a frozen
    // H layer is exactly the crystal plus electrons, with no extrapolated BC22/exchange residue.
    const auto cold_ions=[&](const K& t)->K {
      const auto l=ion_ocp_liquid_jet(t.value(),ln.value(),A,Z,Z==1.&&ocp_proton_reference(o.hhe_proton_polarization)?IonScreening::ocp:IonScreening::fitted_screening,o.liquid_continuation_gamma);
      const K fl=as_K(l,t,ln);
      if(!o.cold_envelope_softmin)return fl;
      // Quantum envelope join: canonical soft-min of liquid and crystal (0.01 kT/ion), since the
      // liquid continuation alone loses a positive cv well inside the crystal.
      const auto c1=ion_ocp_solid_jet(t.value(),ln.value(),A,Z,IonScreening::fitted_screening,false,HydrogenFreezing::off,true);
      const K fs=as_K(c1,t,ln);
      const double W=.01*constants::R_gas/A;
      const K D=(fs-fl)/W;
      return D.value()>36?fl:(D.value()<-36?fs:K(fl-W*log(1+exp(-D))));
    };
    const auto warm_ions=[&](const K& t)->K {
      const K f=io::classical_liquid(io::plasma(t,ln,A,Z),o.liquid_continuation_gamma);
      K total=(constants::R_gas/A)*f;
      // Ideal-Fermi second virial: F_ex/N = s kT xi/2^(5/2),
      // xi = n_e lambda^3/2 for spin-1/2 protons at the common electron density.
      if(o.proton_exchange_scale>0 && A==1. && Z==1.) {
        const double l3=std::pow(2*pi*hbar*hbar/(constants::amu*constants::kB),1.5);
        const K xi=.5*l3*exp(ln-1.5*t);
        total=total+(o.proton_exchange_scale*constants::R_gas/std::pow(2.,2.5))*xi;
      }
      // Quantum term: the production Baiko-Chugunov implementation itself (He isotopes; H and metals by default).
      return total+as_K(detail::bc22_liquid_quantum_per_mass(t.value(),ln.value(),A,Z),t,ln);
    };
    K ions;
    constexpr double seam=35000.;
    if(ion_mixture_phase_cold_interface&&T<seam) {
      // v2 (solar-grid-v2-dec07): the cold closure met the warm ion model at 35,000 K with a step in
      // energy (1.7e12 erg/g in pure H at rho 268, worth 12,000 K of heat capacity) that pinned a zone
      // of 0.10 Msun on the seam at Teff 363 K. Add to the cold closure the term a(rho)+b(rho) T that
      // makes F and dF/dT continuous at the seam: E, S and P are then continuous, cv keeps its step.
      const K t0=K::variable(std::log(seam),0);
      const K gap=warm_ions(t0)-cold_ions(t0);
      const K dn=ln-ln.value();
      const K a=gap.derivative({0,0})+dn*(gap.derivative({0,1})+dn*(gap.derivative({0,2})/2+dn*(gap.derivative({0,3})/6)));
      const K b=gap.derivative({1,0})+dn*(gap.derivative({1,1})+dn*(gap.derivative({1,2})/2));
      // The jets are of F/T: a term a+b T in F is b + a/T here, matched in value and ln T slope at the seam.
      // Not in the quantum envelope model (cold_envelope_softmin): it never reaches the seam and has its own
      // join at 12,000 K; there the term drove cv negative near 880 K, 0.9 g/cm3 (0.10 Msun at Teff 54 K).
      ions=o.cold_envelope_softmin?cold_ions(lt):cold_ions(lt)+a+b*(1-exp(std::log(seam)-lt));
    } else ions=warm_ions(lt);
    const K total=ions+(Z/A)*E;
    HelmholtzJet out{};
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[i][j]=total.derivative({i,j});
    return out;
  });
  if(o.nonlinear_hhe_mixing) {
    const auto d=detail::hhe_mixing::jets(detail::hhe_mixing::corrections(T,rho,c)[0]);
    for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
      out[k][i][j]+=d[k][i][j];
  }
  if(o.interface_latent_scale>0 && c.X[0]>.25*o.trace_hydrogen && rho<6.5e3 && c.Z()<2e-8) {
    using J=detail::Taylor3<5>;
    const J lt=J::variable(std::log(T),0),lr=J::variable(std::log(rho),1);
    const J x=J::variable(c.X[0],2),y3=J::variable(c.X[1],3),z=J::variable(c.Z(),4);
    const auto rising=[](const J& v,double lo,double hi){
      if(v.value()<=lo)return J(0);if(v.value()>=hi)return J(1);const auto u=(v-lo)/(hi-lo);return u*u*u*(10+u*(-15+6*u));};
    // Integral of the ramp in Gamma: (hi-lo)(2.5u^4-3u^5+u^6), then linear above hi.
    const auto integral=[](const J& g,double lo,double hi){
      if(g.value()<=lo)return J(0);
      if(g.value()>=hi)return (hi-lo)*.5+(g-hi);
      const auto u=(g-lo)/(hi-lo),u4=u*u*u*u;return (hi-lo)*u4*(2.5-3*u+u*u);};
    const J he4=1-x-y3-z,n=x+y3/3.+he4/4.;
    const J ye=x+(2./3)*y3+.5*he4+gs98_ion_moment(1)*z;
    const J moment=(x+std::pow(2.,5./3)*(y3/3.+he4/4.))/n;
    const J gmix=io::plasma(lt,lr+detail::log(ye/constants::amu),4.,2.).gami*moment/std::pow(2.,5./3);
    const J weight=rising(x,.25*o.trace_hydrogen,o.trace_hydrogen)*(1-rising(lr,std::log(6e3),std::log(6.5e3)))
        *(1-rising(z,1e-8,2e-8));
    if(weight.value()>0 && gmix.value()>140) {
      const J f=(-o.interface_latent_scale*.77/175*constants::R_gas)*n*weight*integral(gmix,140,250);
      const auto d=detail::hhe_mixing::jets(f);
      for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[k][i][j]+=d[k][i][j];
    }
  }
  if(o.mixture_phase) {
    MixturePhaseOptions p;p.proton_polarization=o.hhe_proton_polarization;p.liquid_continuation_gamma=o.liquid_continuation_gamma;p.width=o.phase_width;p.minimum_solid_gamma=o.minimum_solid_gamma;p.trace_hydrogen=o.trace_hydrogen;
    p.trace_quantum_extension=o.trace_quantum_extension;
    p.crystal_quantum_extension=o.crystal_quantum_extension;p.warm_liquid_mixture_coupling=o.warm_liquid_mixture_coupling;p.interface_liquid_window=o.interface_liquid_window;
    p.reduced_hydrogen_anharmonic=o.reduced_hydrogen_anharmonic;
  p.hydrogen_freezing=o.hydrogen_freezing;
    p.nonlinear_hhe_mixing=o.nonlinear_hhe_mixing;
    p.crystal_continuation=o.crystal_continuation;p.continuation_theta=o.continuation_theta;p.continuation_margin=o.continuation_margin;p.continuation_theta_max=o.continuation_theta_max;
    const auto d=ion_mixture_phase_difference_jets(T,rho,c,channels,p);
    for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[k][i][j]+=d[k][i][j];
  }
  if(o.separated_core_phase && !o.enriched_core) {
    const auto phase=separated_ion_phase(T,rho,c,o.core_ion_spacing,o.core_electron_spacing,o.core_helium_impurity,o.core_helium_width,o.core_helium_tm_match);
    for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
      out[k][i][j]+=phase.correction[k][i][j];
  }
  return out;
}
HelmholtzJet cold_helium_component_jet(int component,double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  check_domain(T,rho,c,1,o);
  if(component<0||component>1)fail("electron component must be 0 (ideal) or 1 (exchange-correlation)");
  const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+gs98_ion_moment(1)*c.Z();
  const auto parts=electron_parts(K::variable(std::log(T),0),K::variable(std::log(rho*Ye/constants::amu),1));
  HelmholtzJet out{};
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[i][j]=Ye*parts[component].derivative({i,j});
  return out;
}
void cold_helium_validate(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  check_join(o);check_domain(T,rho,c,10,o);
}
double cold_helium_join_weight(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  check_join(o);
  return falling(std::log(T),std::log(o.join_cold),std::log(o.join_hot),o.third_derivative_join)[0]
      *density_weight(rho,o)[0]*falling(c.X[0],o.hydrogen_join_full,o.hydrogen_join_zero,o.third_derivative_join)[0];
}
std::array<double,6> cold_helium_solid_response(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  check_join(o);
  if(o.enriched_core && o.separated_core_phase) {
    const auto core_options=enriched_core_options(o);
    const auto wt=falling(std::log(T),std::log(core_options.join_cold),std::log(core_options.join_hot),true);
    const auto wx=falling(c.X[0],core_options.hydrogen_join_full,core_options.hydrogen_join_zero,true);
    const auto wr=density_weight(rho,core_options);
    const std::array<double,6> w{wt[0]*wx[0]*wr[0],wt[1]*wx[0]*wr[0],wt[0]*wx[0]*wr[1],wt[0]*wx[1]*wr[0],0,0};
    auto outer=o;outer.enriched_core=false;outer.separated_core_phase=false;
    if(w[0]==0)return cold_helium_solid_response(T,rho,c,outer);
    auto result=cold_helium_solid_response(T,rho,c,core_options);
    if(w[0]==1)return result;
    const auto old=cold_helium_solid_response(T,rho,c,outer);
    for(unsigned k=0;k<6;++k)result[k]+=(1-w[0])*old[k];
    for(unsigned k=1;k<6;++k)result[k]-=w[k]*old[0];
    return result;
  }
  if(!o.mixture_phase && !o.separated_core_phase)return {};
  const auto wt=falling(std::log(T),std::log(o.join_cold),std::log(o.join_hot),o.third_derivative_join);
  const auto wx=falling(c.X[0],o.hydrogen_join_full,o.hydrogen_join_zero,o.third_derivative_join);
  const auto wr=density_weight(rho,o);
  const double core=wt[0]*wx[0]*wr[0];
  std::array<double,6> weight{core,wt[1]*wx[0]*wr[0],wt[0]*wx[0]*wr[1],wt[0]*wx[1]*wr[0],0,0};
  if(core>0)check_domain(T,rho,c,10,o);
  if(o.dense_transition && core<1) {
    const auto dt=falling(std::log(T),std::log(2e5),std::log(3e5));
    const auto dr=falling(std::log(rho),std::log(300.),std::log(600.));
    const double dense=dt[0]*(1-dr[0]);
    if(dense>0) {
      dense_hhe_transition_validate(T,rho,c,o);
      weight[0]=core+(1-core)*dense;
      for(unsigned k=1;k<6;++k)weight[k]*=1-dense;
      weight[1]+=(1-core)*dt[1]*(1-dr[0]);
      weight[2]-=(1-core)*dt[0]*dr[1];
    }
  }
  if(weight[0]==0)return {};
  if(o.separated_core_phase) {
    const auto raw=separated_ion_phase(T,rho,c,o.core_ion_spacing,o.core_electron_spacing,o.core_helium_impurity,o.core_helium_width,o.core_helium_tm_match).solid;
    auto result=raw;
    for(auto& v:result)v*=weight[0];
    for(unsigned k=1;k<6;++k)result[k]+=raw[0]*weight[k];
    return result;
  }
  MixturePhaseOptions p;p.proton_polarization=o.hhe_proton_polarization;p.liquid_continuation_gamma=o.liquid_continuation_gamma;
  p.trace_quantum_extension=o.trace_quantum_extension;
  p.crystal_quantum_extension=o.crystal_quantum_extension;p.warm_liquid_mixture_coupling=o.warm_liquid_mixture_coupling;p.interface_liquid_window=o.interface_liquid_window;
  p.reduced_hydrogen_anharmonic=o.reduced_hydrogen_anharmonic;
  p.hydrogen_freezing=o.hydrogen_freezing;
  p.nonlinear_hhe_mixing=o.nonlinear_hhe_mixing;
  p.crystal_continuation=o.crystal_continuation;p.continuation_theta=o.continuation_theta;p.continuation_margin=o.continuation_margin;p.continuation_theta_max=o.continuation_theta_max;
  p.width=o.phase_width;p.minimum_solid_gamma=o.minimum_solid_gamma;p.trace_hydrogen=o.trace_hydrogen;
  const auto raw=ion_mixture_phase_weight_response(T,rho,c,p);
  auto result=raw;
  for(auto& v:result)v*=weight[0];
  for(unsigned k=1;k<6;++k)result[k]+=raw[0]*weight[k];
  return result;
}

std::array<HelmholtzJet,10> cold_helium_alignment_jets(const ColdHeliumTable& table,double T,double rho,
    const Composition& c,std::size_t channels,const ColdHeliumOptions& o) {
  check_join(o);
  const double T1=o.join_cold,T2=o.join_hot;
  std::array<HelmholtzJet,10> t1,t2;
  try{t1=table(T1,rho,c,channels);t2=table(T2,rho,c,channels);}
  catch(const std::exception& e){fail(std::string("join anchor outside table support: ")+e.what());}
  const auto b1=cold_helium_material_jets(T1,rho,c,channels,o),b2=cold_helium_material_jets(T2,rho,c,channels,o);
  // F/T = a_ref + (a-a_ref)*h(ln T) + b/T. The reference is independent
  // of density but retains composition derivatives. Its cold thermal pressure
  // vanishes; the transition's heat capacity follows from the same potential.
  std::array<double,4> h{1,0,0,0};
  std::array<HelmholtzJet,10> r1{},r2{},c1{},c2{};bool faded=false;
  if(o.alignment_entropy_fade>0 && T<T1) {
    const double lo=std::log(T1)-o.alignment_entropy_fade*std::log(10.),hi=std::log(T1);
    const auto f=falling(std::log(T),lo,hi,o.third_derivative_join); // 1 at lo, 0 at hi
    h={1-f[0],-f[1],-f[2],-f[3]};faded=true;
    const double rr=o.density_join_full;
    try{r1=table(T1,rr,c,channels);r2=table(T2,rr,c,channels);}
    catch(const std::exception& e){fail(std::string("alignment fade reference outside table support: ")+e.what());}
    c1=cold_helium_material_jets(T1,rr,c,channels,o);c2=cold_helium_material_jets(T2,rr,c,channels,o);
  }
  std::array<HelmholtzJet,10> g{};
  for(std::size_t k=0;k<channels;++k){
    const unsigned order=k==0?0:(k<4?1:2);
    double aref=0;
    if(faded){const double d1=r1[k][0][0]-c1[k][0][0],d2=r2[k][0][0]-c2[k][0][0];const double bb=(d1-d2)/(1/T1-1/T2);aref=d1-bb/T1;}
    for(unsigned j=0;j+order<=3;++j){
      const double d1=t1[k][0][j]-b1[k][0][j],d2=t2[k][0][j]-b2[k][0][j];
      const double b=(d1-d2)/(1/T1-1/T2),a=d1-b/T1;
      const double da=j==0?a-aref:a;                    // density derivatives of a_ref vanish
      for(unsigned i=0;i+j+order<=3;++i)
        g[k][i][j]=(i==0&&j==0?aref:0.)+da*h[i]+(i==0?b/T:b*((i%2)?-1.:1.)/T);
    }
  }
  return g;
}

std::array<HelmholtzJet,10> cold_helium_joined_jets(const ColdHeliumTable& table,double T,double rho,
    const Composition& c,std::size_t channels,const ColdHeliumOptions& o) {
  check_join(o);
  if(!(std::isfinite(T)&&T>0))fail("invalid state or derivative request");
  const auto wt=falling(std::log(T),std::log(o.join_cold),std::log(o.join_hot),o.third_derivative_join);
  const auto wx=falling(c.X[0],o.hydrogen_join_full,o.hydrogen_join_zero,o.third_derivative_join);
  const auto wr=density_weight(rho,o);
  if(wt[0]==0||wx[0]==0||wr[0]==0)return table(T,rho,c,channels);
  auto base=cold_helium_material_jets(T,rho,c,channels,o);
  const auto g=cold_helium_alignment_jets(table,T,rho,c,channels,o);
  for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)base[k][i][j]+=g[k][i][j];
  if(wt[0]==1&&wx[0]==1&&wr[0]==1)return base;
  std::array<HelmholtzJet,10> old;
  try{old=table(T,rho,c,channels);}
  catch(const std::exception& e){fail(std::string("fractional join weight needs the production table: ")+e.what());}
  // Differentiate the same weighted potential in temperature, density and
  // composition, including derivatives of all three weights.
  constexpr unsigned binomial[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  auto order=[](std::size_t k){return k==0?0u:(k<4?1u:2u);};
  std::array<HelmholtzJet,10> e{};
  for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j+order(k)<=3;++j)
    for(unsigned a=0;a<=i;++a)for(unsigned b=0;b<=j;++b)
      e[k][i][j]+=binomial[i][a]*binomial[j][b]*wt[a]*wr[b]*(base[k][i-a][j-b]-old[k][i-a][j-b]);
  // Hessian channel of the (X, b) pair: 4 (X,X), 5 (X,Y3), 6 (X,Z).
  std::array<HelmholtzJet,10> out=old;
  for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j+order(k)<=3;++j) {
    double v=wx[0]*e[k][i][j];
    if(k==1)v+=wx[1]*e[0][i][j];
    else if(k==4)v+=2*wx[1]*e[1][i][j]+wx[2]*e[0][i][j];
    else if(k==5||k==6)v+=wx[1]*e[k-3][i][j];
    out[k][i][j]+=v;
  }
  return out;
}
} // namespace ember

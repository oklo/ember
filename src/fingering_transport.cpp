#include "ember/ion_phase.hpp"
#include "ember/fingering_transport.hpp"
#include "ember/fingering.hpp"
#include "ember/viscosity.hpp"
#include "ember/convection.hpp"
#include "ember/eos_component.hpp"
#include "ember/constants.hpp"
#include "ember/ionized_hydrogen_domain.hpp"
#include "thermal_transport.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <limits>
#include <stdexcept>
#include <iomanip>
#include <sstream>

namespace ember {
// Trace metal (Z<1e-9) density contrast admitted relative to the thermal restoring contrast (default 1e-6).
double fingering_metal_trace_ratio=1e-6;
bool fingering_coulomb_crystal_exclusion=false;
namespace {
constexpr double pi=std::numbers::pi;
MetalSpeciesMatrix inverse(MetalSpeciesMatrix a) {
  MetalSpeciesMatrix b{};for(std::size_t i=0;i<3;++i)b[i][i]=1;
  for(std::size_t j=0;j<3;++j) {
    std::size_t pivot=j;for(std::size_t i=j+1;i<3;++i)if(std::abs(a[i][j])>std::abs(a[pivot][j]))pivot=i;
    if(a[pivot][j]==0)throw std::domain_error("fingering: singular diffusion response");
    std::swap(a[j],a[pivot]);std::swap(b[j],b[pivot]);
    const double divisor=a[j][j];
    for(std::size_t k=0;k<3;++k){a[j][k]/=divisor;b[j][k]/=divisor;}
    for(std::size_t i=0;i<3;++i)if(i!=j) {
      const double factor=a[i][j];
      for(std::size_t k=0;k<3;++k){a[i][k]-=factor*a[j][k];b[i][k]-=factor*b[j][k];}
    }
  }
  return b;
}
MetalCNFaceResponse mixing_flux(const BrownFingeringTransport::Face& f,
    const Composition& a,const Composition& b,bool derivatives=false) {
  const auto left=metal_cn_abundances(a),right=metal_cn_abundances(b);
  const MetalSpeciesVector contrast{a.X[0]-b.X[0],a.X[1]-b.X[1],a.Z()-b.Z()};
  MetalSpeciesFaceResponse cross;
  for(std::size_t row=0;row<3;++row)for(std::size_t col=0;col<3;++col)
    if(row!=2 || col!=2) {
      cross.rate[row]+=f.mixing_conductance[row][col]*contrast[col];
      if(derivatives) {
        cross.dleft[row][col]=f.mixing_conductance[row][col];
        cross.dright[row][col]=-f.mixing_conductance[row][col];
      }
    }
  // Direct turbulent diffusion mixes each CN isotope, even at zero total-Z
  // gradient. Cross terms advect the metal group with its existing upwind rule.
  auto result=common_metal_cn_flux(cross,a,b,derivatives);
  for(std::size_t j=2;j<METAL_CN_SIZE;++j) {
    result.rate[j]+=f.mixing_conductance[2][2]*(left[j]-right[j]);
    if(derivatives) {
      result.dleft[j][j]+=f.mixing_conductance[2][2];
      result.dright[j][j]-=f.mixing_conductance[2][2];
    }
  }
  return result;
}
}

BrownFingeringTransport::BrownFingeringTransport(const MaterialEos& eos,
    const Opacity& radiation,const MetalMicroscopicTransport& base,
    const ScreenedCollisionTransport& collisions,OscillatoryMixing oscillatory)
    :eos_(eos),radiation_(radiation),base_(base),collisions_(collisions),oscillatory_(oscillatory) {
  if(radiation.includes_conduction())
    throw std::invalid_argument("fingering: opacity must contain radiation only");
}

void BrownFingeringTransport::select_trace_abundance_limit(double value) {
  if(!(std::isfinite(value) && value>=0 && value<=1e-8))
    throw std::invalid_argument("fingering trace abundance limit must be in [0,1e-8]");
  trace_abundance_limit_=value;
  invalidate_jacobians();
}

void BrownFingeringTransport::select_warm_thermohaline(double alpha) {
  if(!(std::isfinite(alpha) && alpha>=0 && alpha<=1e4))
    throw std::invalid_argument("warm thermohaline efficiency must be in [0,1e4]");
  warm_alpha_=alpha;
  invalidate_jacobians();
}

void BrownFingeringTransport::select_viscosity(Viscosity v) {
  if(!(std::isfinite(v.scale) && v.scale>=.1 && v.scale<=10))
    throw std::invalid_argument("fingering viscosity scale must be in [0.1,10]");
  viscosity_=v;
  invalidate_jacobians();
}
void BrownFingeringTransport::select_jacobian_reuse(double relative,std::size_t faces) {
  if(!(std::isfinite(relative) && relative>=0 && relative<=.1) || (relative>0 && faces==0))
    throw std::invalid_argument("fingering Jacobian reuse requires a fraction in [0,0.1] and a nonempty face store");
  reuse_relative_=relative;slots_.assign(relative>0?faces:0,JacobianSlot{});
  reuse_hits_=0;reuse_formed_=0;
}
LiquidViscosityResponse BrownFingeringTransport::viscosity(double T,double rho,double Z,double A) const {
  double gamma=0;
  auto r=viscosity_.hold_strong_coupling?ocp_liquid_viscosity_held(T,rho,Z,A,gamma):ocp_liquid_viscosity(T,rho,Z,A);
  if(gamma>0) {
    held_.fetch_add(1,std::memory_order_relaxed);
    double previous=held_gamma_.load(std::memory_order_relaxed);
    while(previous<gamma && !held_gamma_.compare_exchange_weak(previous,gamma,std::memory_order_relaxed)) {}
  }
  r.value.electron*=viscosity_.scale;r.value.ion_classical*=viscosity_.scale;
  for(auto& row:r.partials)for(double& d:row)d*=viscosity_.scale;
  return r;
}
BrownFingeringTransport::Face BrownFingeringTransport::face(std::size_t index,
    double mlo,double mhi,const Point& lo,const Composition& a,const Point& hi,
    const Composition& b) const {
  if(a.X==b.X)return {};
  if(pattern_metals_ && (a.inert_group_shares || b.inert_group_shares)) {
    auto ap=a,bp=b;ap.inert_group_shares.reset();bp.inert_group_shares.reset();
    return face(index,mlo,mhi,lo,ap,hi,bp);
  }
  // The default suppresses unresolved buoyancy at a few abundance spacings.
  // An explicitly chosen larger limit neglects fluid mixing in trace-only
  // H layers. Neither branch changes stored species or microscopic fluxes;
  // the optional approximation is not a claim of linear stability.
  auto minor=[](const Composition& c) {
    double total=0;
    for(std::size_t k=1;k<c.X.size();++k) {
      if(!(c.X[k]>=0))return std::numeric_limits<double>::infinity();
      total+=c.X[k];
    }
    return total;
  };
  const double trace_resolution=std::max(trace_abundance_limit_,
      64*std::numeric_limits<double>::epsilon());
  if(a.X[0]>.999 && b.X[0]>.999 && minor(a)<=trace_resolution && minor(b)<=trace_resolution)
    return {};
  const double Tlo=std::exp(lo.lnT),Thi=std::exp(hi.lnT);
  const double rlo=std::exp(lo.lnrho),rhi=std::exp(hi.lnrho);
  // Coulomb-crystal exclusion: no fingering where the ion coupling Gamma=<Z^5/3> e^2/(a_e k T) >= 175 at both ends
  // (e.g. cold metallic H layers that the EOS solid weight does not flag); ions in a crystal do not mix.
  if(fingering_coulomb_crystal_exclusion) {
    auto gamma=[](double T,double rho,const Composition& c){
      const double ne=c.mu_elec_inv()*constants::NA*rho,ae=std::cbrt(3/(4*pi*ne));
      const double z53=(c.X[0]+c.X[1]*std::pow(2.,5./3)/3+c.X[2]*std::pow(2.,5./3)/4)/std::max(c.X[0]+c.X[1]/3+c.X[2]/4,1e-300);
      return z53*4.80320471e-10*4.80320471e-10/(ae*constants::kB*T);};
    if(gamma(std::exp(lo.lnT),std::exp(lo.lnrho),a)>=175 && gamma(std::exp(hi.lnT),std::exp(hi.lnrho),b)>=175)return {};
  }
  if(solid_weight_) {
    const double left=solid_weight_(Tlo,rlo,a),right=solid_weight_(Thi,rhi,b);
    if(!(std::isfinite(left)&&left>=0&&left<=1&&std::isfinite(right)&&right>=0&&right<=1))
      throw std::domain_error("fingering: invalid EOS solid weight");
    if(left>=.5 || right>=.5)return {};
  }
  const double T=.5*(Tlo+Thi),rho=.5*(rlo+rhi),mass=.5*(mlo+mhi);
  const auto e0=eos_.eval(Tlo,rlo,a),e1=eos_.eval(Thi,rhi,b);
  const double P=.5*(e0.P+e1.P),cp=.5*(e0.cp+e1.cp),ad=.5*(e0.grad_ad+e1.grad_ad);
  // With the warm closure selected, the face pressure contrast is the structure's discrete hydrostatic one
  // (structure.cpp: dlnP = -G m_b dm/(4 pi r_b^4 P_b)), not the EOS pressure at the frozen (T,rho) and the trial
  // composition of a species solve: near the centre a trial composition difference can cancel the ~1e-8
  // hydrostatic step and leave an unresolved or reversed contrast. Identical at a converged structure.
  const double dp=warm_alpha_>0
      ? -constants::G*.5*(mlo+mhi)*(mhi-mlo)/(4*pi*std::pow(.5*(std::exp(lo.lnr)+std::exp(hi.lnr)),4)*.5*(e0.P+e1.P))
      : std::log(e1.P/e0.P);
  const double delta=.5*(e0.delta+e1.delta);
  const double B=composition_buoyancy(eos_,T,P,delta,dp,a,b,rho).B;
  Face result;
  if(dp==0 || !(cp>0 && mass>0 && mhi>mlo))
    throw std::domain_error("fingering: invalid face geometry or thermodynamics");
  const double grad=(hi.lnT-lo.lnT)/dp;
  // Retain the marginal warm rate across Ledoux neutrality; the MLT
  // conductance is held fixed during a species solve.
  const bool ledoux_unstable=grad<ad && grad>=ad+B;
  if(grad>=ad || (ledoux_unstable && !(warm_alpha_>0)))return result;
  result.density_ratio=B==0?std::numeric_limits<double>::infinity():(ad-grad)/(-B);

  const auto c=mean_composition(a,b);
  // v2 (solar-grid-v2-dec07): cold closure, as for microscopic exchange: below 4500 K all material is
  // crystalline and fingering is taken as frozen. Without this the metal-group faces of 0.10 Msun ask
  // the collision table for a coupling just past its edge at Teff 73 K.
  if(ion_mixture_phase_cold_interface && T<4500)return result;
  // Pressure ionization supports these colder, low-metal liquid layers.
  // The EOS, collision and viscosity limits still apply independently.
  const double minimum_T=pressure_ionized_hhe(rho,c.Z()) ? 0. : std::min(
      c.Z()<=1e-8 && rho>=1000 ? 7e4
      : c.Z()<=1e-8 && rho>=500 && c.X[0]>=.99 ? 8.5e4 : 1e5,
      ionized_hydrogen_temperature_floor(rho,c.X[0],c.Z()));
  const bool outside_domain=(c.basis!=AbundanceBasis::baryon_mass || c.metal_inventory!=MetalInventory::gs98
      || c[Species::H2]!=0 || c.Z()>1e-6 || !(c.X[0]>0 && c.X[1]>0 && c.X[2]>0)
      || rho<300 || T<minimum_T);
  // Classifying a trace-He face as stable needs microscopic diffusion,
  // not a nonlinear turbulent viscosity. In this pressure-ionized H range
  // we may perform that test outside the assessed mixing domain, but only
  // with a large stability margin. An unstable result still refuses.
  const bool trace_stability = c.basis==AbundanceBasis::baryon_mass
      && c.metal_inventory==MetalInventory::gs98 && c[Species::H2]==0
      && c.X[0]>.999 && minor(a)<=1e-10 && minor(b)<=1e-10
      && pressure_ionized_hhe(rlo,a.Z()) && pressure_ionized_hhe(rhi,b.Z());
  const bool warm_eligible=warm_alpha_>0 && !trace_stability && c.basis==AbundanceBasis::baryon_mass
      && c.metal_inventory==MetalInventory::gs98 && c[Species::H2]==0 && T>=minimum_T;
  if(ledoux_unstable && !(outside_domain && warm_eligible))return result;
  auto refuse_domain=[&]() {
    std::ostringstream message;
    message << std::setprecision(4)
      << "fingering coefficients require cold dense baryonic H/He liquid with negligible metals"
      << " (face=" << index << ", T=" << T << ", minimum=" << minimum_T
      << ", rho=" << rho << ", X=" << c.X[0] << ", Y3=" << c.X[1]
      << ", Y4=" << c.X[2] << ", Z=" << c.Z() << ", B=" << B << ')';
    throw std::domain_error(message.str());
  };
  if(outside_domain) {
    if(B<0) {
      // Tiny composition contrasts can be smaller than the error in two
      // separate density inversions. Resolve their sign from the EOS response
      // at fixed pressure; a negative result still requires supported mixing.
      const std::array<double,3> dx{b.X[0]-a.X[0],b.X[1]-a.X[1],b.Z()-a.Z()};
      if(c.basis==AbundanceBasis::baryon_mass && c.metal_inventory==MetalInventory::gs98
          && c[Species::H2]==0 && c.Z()<=1e-6 && c.X[0]>.999
          && std::max({std::abs(dx[0]),std::abs(dx[1]),std::abs(dx[2])})
             <std::sqrt(std::numeric_limits<double>::epsilon())) {
        if(ion_mixture_phase_cold_interface && T<4500)return result;
  const double rp=eos_.rho_from_PT(T,P,c,rho);
        const auto response=eos_.isobaric_composition_response(T,rp,c,{c.X[0]>0,c.X[1]>0,c.Z()>0});
        double contrast=0;
        for(unsigned j=0;j<3;++j)if(dx[j]!=0)
          contrast=std::fma(response.dlnRho[j],dx[j],contrast);
        const double resolved=contrast/(delta*dp);
        // He4 is the dependent fraction. Near pure H, rounding the
        // dominant H abundance leaves an uncertainty of order epsilon in
        // the residual He4 and therefore in its density contrast. Do not
        // request an unsupported mixing law for an unresolved sign. Require
        // the thermal restoring contrast to exceed that bound by 64 times.
        const double density_roundoff=std::numeric_limits<double>::epsilon()
          *(std::abs(a.X[0])+std::abs(b.X[0]))*std::abs(response.dlnRho[0]);
        const bool unresolved=std::abs(contrast)<=density_roundoff
          && -delta*dp*(ad-grad)>64*density_roundoff;
        if(resolved>=0 || unresolved) {
          result.density_ratio=resolved==0 || unresolved?std::numeric_limits<double>::infinity():(ad-grad)/(-resolved);
          return result;
        }
      }
      if(warm_eligible) {
        const auto heat=base_.heat(index,mlo,mhi,lo,a,hi,b,false);
        const double opacity=.5*(radiation_.eval(Tlo,rlo,a).kappa+radiation_.eval(Thi,rhi,b).kappa);
        const double conductivity=4*constants::a_rad*constants::c*T*T*T/(3*rho*opacity)+heat.conductivity;
        const double D=1.5*warm_alpha_*conductivity/(rho*cp)*std::min(1.,(-B)/(ad-grad));
        const double r=.5*(std::exp(lo.lnr)+std::exp(hi.lnr)),area_mass=4*pi*r*r*rho;
        const double geometry=area_mass*area_mass/(mhi-mlo);
        result.diffusivity=D;result.mass_conductance=geometry*D;
        for(std::size_t j=0;j<3;++j)result.mixing_conductance[j][j]=geometry*D;
        if(!(std::isfinite(result.mass_conductance) && result.mass_conductance>=0))
          throw std::domain_error("fingering: invalid warm thermohaline diffusivity");
        return result;
      }
      // v2 (solar-grid-v2-dec07): outside the assessed domain, a face in a layer that is hydrogen to
      // within 1e-6 by mass gets no fingering mixing instead of a refusal. There is nothing to mix.
      if(!trace_stability && c.X[0]>.999 && c.X[1]+c.X[2]+c.Z()<1e-6)return result;
      if(!trace_stability)refuse_domain();
    } else return result;
  }
  const double rp=eos_.rho_from_PT(T,P,c,rho);
  const auto p=eos_.isobaric_composition_response(T,rp,c,{c.X[0]>0,c.X[1]>0,c.Z()>0});
  const std::array<double,3> dx{b.X[0]-a.X[0],b.X[1]-a.X[1],b.Z()-a.Z()};
  const double thermal_buoyancy=-delta*dp*(ad-grad);
  if(!(thermal_buoyancy>0))throw std::domain_error("fingering: pressure must decrease outwards");
  if(p.dlnRho[0]*dx[0]<=0 && p.dlnRho[1]*dx[1]<=0 && B>=0)return result;
  const double hhe_drive=std::abs(p.dlnRho[0]*dx[0])+std::abs(p.dlnRho[1]*dx[1]);
  // A negligible cold metal trace may exceed 1e-3 of an equally negligible H/He drive. Keep the
  // refusal unless its buoyancy could matter against the thermal restoring contrast.
  if(c.Z()>0 && std::abs(p.dlnRho[2]*dx[2])>1e-3*hhe_drive && !(c.Z()<1e-9 && std::abs(p.dlnRho[2]*dx[2])<fingering_metal_trace_ratio*thermal_buoyancy)) {
    std::ostringstream message;
    message << std::setprecision(4)
      << "fingering: metal buoyancy needs an additional active field"
      << " (face=" << index << ", T=" << T << ", rho=" << rho
      << ", X=" << c.X[0] << ", Y3=" << c.X[1] << ", Z=" << c.Z()
      << ", H contrast=" << p.dlnRho[0]*dx[0]
      << ", He3 contrast=" << p.dlnRho[1]*dx[1]
      << ", metal contrast=" << p.dlnRho[2]*dx[2]
      << ", thermal contrast=" << thermal_buoyancy << ", B=" << B << ')';
    throw std::domain_error(message.str());
  }
  const auto electron=ElectronGas{}.eval_with_derivatives(T,rho,c);
  const double stiffness=electron.dP_dlnRho/(c.mu_elec_inv()*constants::NA*rho);
  const double screening=ScreenedCollisionTransport::screening_length(T,rho,c.X[0],c.X[1],c.Z(),stiffness,true);
  const auto kinetic=collisions_.bulk_metal_eval(T,rho,c.X[0],c.X[1],c.Z(),screening);
  const std::array<bool,3> active{c.X[0]>0,c.X[1]>0,c.Z()>0};
  MetalSpeciesMatrix chemical{};
  for(std::size_t j=0;j<3;++j)if(active[j])for(std::size_t k=0;k<3;++k)if(active[k])
    for(std::size_t l=0;l<3;++l)if(active[l])
      chemical[j][l]+=kinetic.mobility[j][k]*p.potential_hessian[k][l]/rho;
  const double gap2=std::pow(chemical[0][0]-chemical[1][1],2)+4*chemical[0][1]*chemical[1][0];
  if(gap2<0)throw std::domain_error("fingering: unresolved real composition diffusion modes");
  const double gap=std::sqrt(gap2),trace=chemical[0][0]+chemical[1][1];
  const std::array<double,2> eigenvalues{.5*(trace-gap),.5*(trace+gap)};
  if(!(eigenvalues[0]>0))throw std::domain_error("fingering: composition diffusion is not positive");
  std::array<double,2> drive{};
  const double net=-B/(ad-grad);
  if(gap>1e-10*trace) {
    // Spectral projector onto the slower chemical mode. Its complement takes
    // the remaining finite-face Ledoux contrast, retaining the same total B
    // as the thermal equations. This is a local linearization of the EOS.
    double slow=0;
    for(std::size_t j=0;j<2;++j)for(std::size_t k=0;k<2;++k)
      slow+=p.dlnRho[j]*(chemical[j][k]-(j==k?eigenvalues[1]:0))*dx[k]/(-gap);
    drive[0]=slow/thermal_buoyancy;drive[1]=net-drive[0];
  } else drive={net,0};
  // Diffusion eigenmodes, rather than individual species, determine the
  // buoyancy response. Two stabilizing modes cannot drive fingering, so no
  // viscosity or heat-transport coefficient is needed to classify this face.
  if(drive[0]<=0 && drive[1]<=0)return result;
  auto heat_coefficients=[&]() {
    const auto heat=base_.heat(index,mlo,mhi,lo,a,hi,b,false);
    const double opacity=.5*(radiation_.eval(Tlo,rlo,a).kappa+radiation_.eval(Thi,rhi,b).kappa);
    const double conductivity=4*constants::a_rad*constants::c*T*T*T/(3*rho*opacity)+heat.conductivity;
    return std::pair{conductivity,conductivity/(rho*cp)};
  };
  if(outside_domain) {
    const double thermal=heat_coefficients().second;
    const double stability = thermal*(std::max(0.,drive[0])/eigenvalues[0]
                                    +std::max(0.,drive[1])/eigenvalues[1]);
    // For 0<tau_i<1, sum(max(gamma_i,0)/tau_i)<=1 excludes any
    // growing (including oscillatory) mode for every positive viscosity.
    // Require another factor 1e4 for this trace-ion classification; it is
    // not an extension of the turbulent mixing coefficients themselves.
    if(thermal>eigenvalues[1] && std::isfinite(stability) && stability<=1e-4)
      return result;
    refuse_domain();
  }
  const auto [conductivity,thermal]=heat_coefficients();
  // Establish stability before requesting a viscosity that is only needed
  // to calculate the growth and saturation of an unstable mode.
  if(two_composition_stable({eigenvalues[0]/thermal,eigenvalues[1]/thermal},drive))return result;
  const double ne=rho*c.mu_elec_inv()/constants::amu;
  // Add electron-ion collision frequencies at the common electron density.
  // The OCP ion viscosity of the average ion is a small, explicitly classical
  // mixture approximation. It is assessed separately from electron momentum.
  double frequency=0,ee=0,numerator=0;
  for(std::size_t j=0;j<3;++j)if(c.X[j]>0) {
    const double Z=nuclides[j].Z,A=mass_numbers[j];
    const auto v=viscosity(T,ne*A*constants::amu/Z,Z,A).value;
    frequency+=c.X[j]*Z/A/c.mu_elec_inv()*v.electron_ion_frequency;
    ee=v.electron_electron_frequency;
    numerator=v.electron*(v.electron_ion_frequency+ee);
  }
  const double Zi=c.mu_elec_inv()/c.mu_ions_inv(),Ai=1/c.mu_ions_inv();
  const auto average=viscosity(T,rho,Zi,Ai).value;
  const double viscosity=(numerator/(frequency+ee)+average.ion_classical)/rho;
  result.prandtl=viscosity/thermal;
  result.diffusivity_ratio=eigenvalues[0]/thermal;
  if(eigenvalues[1]>=thermal) {
    throw std::domain_error("fingering: chemical diffusion is outside the heat-fast closure domain");
  }
  const auto f=two_composition_fingering(result.prandtl,
      {eigenvalues[0]/thermal,eigenvalues[1]/thermal},drive,oscillatory_);
  if(f.regime!=FingeringRegime::fingering)return result;
  result.thermal_nusselt_excess=f.thermal_nusselt_excess;
  MetalSpeciesMatrix relaxation{};
  for(std::size_t j=0;j<3;++j)for(std::size_t k=0;k<3;++k)
    relaxation[j][k]=f.wavenumber_squared*chemical[j][k]/thermal+(j==k?f.growth_rate:0);
  auto response=inverse(relaxation);
  if(f.oscillation_frequency>0) {
    MetalSpeciesMatrix square{},real_response{};
    for(std::size_t j=0;j<3;++j)for(std::size_t k=0;k<3;++k) {
      for(std::size_t l=0;l<3;++l)square[j][k]+=relaxation[j][l]*relaxation[l][k];
      if(j==k)square[j][k]+=f.oscillation_frequency*f.oscillation_frequency;
    }
    const auto inv=inverse(square);
    for(std::size_t j=0;j<3;++j)for(std::size_t k=0;k<3;++k)for(std::size_t l=0;l<3;++l)
      real_response[j][k]+=inv[j][l]*relaxation[l][k];
    response=real_response;
  }
  const double scale=thermal*f.velocity_squared;
  result.diffusivity=scale*.5*(response[0][0]+response[1][1]);
  const double Tlog=detail::logarithmic_temperature<0>(lo.lnT,hi.lnT).value;
  const double conductance=4*pi*constants::G*mass*rho*conductivity*Tlog/P;
  result.heat_luminosity=conductance*f.thermal_nusselt_excess*(grad-ad);
  const double r=.5*(std::exp(lo.lnr)+std::exp(hi.lnr)),area_mass=4*pi*r*r*rho;
  const double geometry=area_mass*area_mass/(mhi-mlo);
  result.mass_conductance=geometry*result.diffusivity;
  for(std::size_t j=0;j<3;++j)for(std::size_t k=0;k<3;++k)
    result.mixing_conductance[j][k]=geometry*scale*response[j][k];
  if(!std::isfinite(result.heat_luminosity+result.mass_conductance) || result.heat_luminosity>0)
    throw std::domain_error("fingering: invalid heat or composition flux");
  return result;
}

void BrownFingeringTransport::exclude_solid(SolidWeight response) {
  if(!response)throw std::invalid_argument("fingering: missing EOS phase response");
  solid_weight_=std::move(response);
  invalidate_jacobians();
}

void BrownFingeringTransport::lag_mixing(const Model& m) const {
  if(!lagged_on_)return;
  std::vector<Face> faces(m.size()-1);
  for(std::size_t i=0;i+1<m.size();++i)faces[i]=face(i,m.m[i],m.m[i+1],m.y[i],m.comp[i],m.y[i+1],m.comp[i+1]);
  lagged_=std::move(faces);
}
void BrownFingeringTransport::add_heat(MicroscopicHeatResponse& out,std::size_t i,
    double ml,double mh,const Point& lo,const Composition& a,const Point& hi,
    const Composition& b,bool derivatives) const {
  if(lagged_on_ && i<lagged_.size()){out.carried_luminosity+=lagged_[i].heat_luminosity;return;}
  const auto f=face(i,ml,mh,lo,a,hi,b);out.carried_luminosity+=f.heat_luminosity;
  if(!derivatives || f.heat_luminosity==0)return;
  constexpr double step=2e-5;
  for(int side=0;side<2;++side)for(int k=0;k<3;++k) {
    auto plus=side?hi:lo,minus=plus;
    auto change=[&](Point& p,double h) {if(k==0)p.lnr+=h;else if(k==1)p.lnrho+=h;else p.lnT+=h;};
    change(plus,step);change(minus,-step);
    const auto fp=side?face(i,ml,mh,lo,a,plus,b):face(i,ml,mh,plus,a,hi,b);
    const auto fm=side?face(i,ml,mh,lo,a,minus,b):face(i,ml,mh,minus,a,hi,b);
    (side?out.dcarried_hi:out.dcarried_lo)[k]+=(fp.heat_luminosity-fm.heat_luminosity)/(2*step);
  }
}
MetalMicroscopicFaceResponse BrownFingeringTransport::metal_eval(std::size_t i,double ml,double mh,
    const Point& lo,const Composition& a,const Point& hi,const Composition& b,bool derivatives) const {
  auto out=base_.metal_eval(i,ml,mh,lo,a,hi,b,derivatives);add_heat(out,i,ml,mh,lo,a,hi,b,derivatives);return out;
}
MicroscopicHeatResponse BrownFingeringTransport::heat(std::size_t i,double ml,double mh,
    const Point& lo,const Composition& a,const Point& hi,const Composition& b,bool derivatives) const {
  auto out=base_.heat(i,ml,mh,lo,a,hi,b,derivatives);add_heat(out,i,ml,mh,lo,a,hi,b,derivatives);return out;
}
MicroscopicHeatResponse BrownFingeringTransport::heat_with_total_metal_rate(std::size_t i,double ml,double mh,
    const Point& lo,const Composition& a,const Point& hi,const Composition& b,
    const MetalSpeciesVector& rates,bool derivatives) const {
  auto out=base_.heat_with_total_metal_rate(i,ml,mh,lo,a,hi,b,rates,derivatives);
  add_heat(out,i,ml,mh,lo,a,hi,b,derivatives);return out;
}
void BrownFingeringTransport::add_mixing_flux(MetalCNFaceResponse& out,std::size_t i,double ml,double mh,
    const Point& lo,const Composition& a,const Point& hi,const Composition& b,bool derivatives) const {
  const bool use_lag=lagged_on_ && i<lagged_.size();
  const auto f=use_lag?lagged_[i]:face(i,ml,mh,lo,a,hi,b);
  if(f.mass_conductance==0)return;
  const bool frozen=derivatives && (use_lag || jacobian_==Jacobian::frozen_coefficients);
  const auto flux=mixing_flux(f,a,b,frozen);
  for(std::size_t row=0;row<METAL_CN_SIZE;++row)out.rate[row]+=flux.rate[row];
  if(!derivatives)return;
  if(frozen) {
    for(std::size_t row=0;row<METAL_CN_SIZE;++row)for(std::size_t col=0;col<METAL_CN_SIZE;++col) {
      out.dleft[row][col]+=flux.dleft[row][col];
      out.dright[row][col]+=flux.dright[row][col];
    }
    return;
  }
  const auto left=metal_cn_abundances(a),right=metal_cn_abundances(b);
  JacobianSlot* slot=reuse_relative_>0 && i<slots_.size()?&slots_[i]:nullptr;
  if(slot && slot->valid && slot->ml==ml && slot->mh==mh) {
    const auto same=[](const Point& x,const Point& y){return x.lnr==y.lnr&&x.lnrho==y.lnrho&&x.lnT==y.lnT&&x.L==y.L;};
    const auto close_composition=[&](const Composition& c,const Composition& anchor) {
      if(c.basis!=anchor.basis || c.metal_inventory!=anchor.metal_inventory
          || c.cn_mass_convention!=anchor.cn_mass_convention
          || c.cn_molality.has_value()!=anchor.cn_molality.has_value()
          || c.inert_group_shares!=anchor.inert_group_shares)return false;
      const auto close=[&](double x,double y){return std::abs(x-y)<=reuse_relative_*std::max(std::abs(x),std::abs(y));};
      for(std::size_t k=0;k<NSPEC;++k)if(!close(c.X[k],anchor.X[k]))return false;
      if(c.cn_molality)for(std::size_t k=0;k<3;++k)
        if(!close((*c.cn_molality)[k],(*anchor.cn_molality)[k]))return false;
      return true;
    };
    const bool close=same(slot->lo,lo)&&same(slot->hi,hi)
      &&close_composition(a,slot->left)&&close_composition(b,slot->right);
    if(close) {
      for(std::size_t row=0;row<METAL_CN_SIZE;++row)for(std::size_t col=0;col<METAL_CN_SIZE;++col) {
        out.dleft[row][col]+=slot->dl[row][col];out.dright[row][col]+=slot->dr[row][col];
      }
      reuse_hits_.fetch_add(1,std::memory_order_relaxed);return;
    }
  }
  MetalCNMatrix dl{},dr{};
  for(int side=0;side<2;++side)for(std::size_t col=0;col<METAL_CN_D;++col) {
    const auto& composition=side?b:a;const auto values=side?right:left;
    // Resolve a sharply varying mixing response without perturbing a trace
    // He4 remainder below the precision of the dominant stored abundance.
    // Retain the previous upper limits when that precision sets the step.
    const double dominant=std::max({composition.X[0],composition.X[1],composition.X[2]});
    const double spacing=std::nextafter(dominant,std::numeric_limits<double>::infinity())-dominant;
    const double step=std::min({1e-6*values[col],1e-3*composition.X[2],
      std::max(1e-5*composition.X[2],131072*spacing)});
    if(step==0)continue;
    auto plus=values,minus=values;plus[col]+=step;minus[col]-=step;
    const auto cp=metal_cn_composition(composition,plus),cm=metal_cn_composition(composition,minus);
    const auto fp=side?face(i,ml,mh,lo,a,hi,cp):face(i,ml,mh,lo,cp,hi,b);
    const auto fm=side?face(i,ml,mh,lo,a,hi,cm):face(i,ml,mh,lo,cm,hi,b);
    const auto rp=side?mixing_flux(fp,a,cp).rate:mixing_flux(fp,cp,b).rate;
    const auto rm=side?mixing_flux(fm,a,cm).rate:mixing_flux(fm,cm,b).rate;
    for(std::size_t row=0;row<METAL_CN_SIZE;++row)
      (side?dr:dl)[row][col]+=(rp[row]-rm[row])/(2*step);
  }
  for(std::size_t row=0;row<METAL_CN_SIZE;++row)for(std::size_t col=0;col<METAL_CN_SIZE;++col) {
    out.dleft[row][col]+=dl[row][col];out.dright[row][col]+=dr[row][col];
  }
  if(slot){*slot={true,ml,mh,lo,hi,a,b,dl,dr};reuse_formed_.fetch_add(1,std::memory_order_relaxed);}
}
} // namespace ember

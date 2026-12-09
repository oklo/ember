#include "ember/hhe_phase.hpp"
#include "ember/cold_helium_base.hpp"
#include "ember/eos_component.hpp"
#include "ember/ion_phase.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/detail/hhe_mixing.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace ember {
namespace {
using J=detail::Taylor3<5>;
using K=detail::Taylor3<2>;
namespace io=detail::ioffe;

// Compose a two-coordinate Taylor expansion with ln(ne)(rho,composition).
// Keeping the full polynomial also retains third composition derivatives.
J lift(const HelmholtzJet& f,const J& dt,const J& dn) {
  const std::array<J,4> t{J(1),dt,dt*dt/2,dt*dt*dt/6};
  const std::array<J,4> n{J(1),dn,dn*dn/2,dn*dn*dn/6};
  J out;
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out=out+t[i]*n[j]*f[i][j];
  return out;
}
HelmholtzJet electron_jet(const EosTerm& e,double T,double rho,double ye) {
  HelmholtzJet j{};const double v=1/(rho*T);
  j[0][0]=e.E/T-e.S;j[1][0]=-e.E/T;j[0][1]=e.P*v;
  j[2][0]=(e.E-e.dE_dlnT)/T;
  j[1][1]=(e.dP_dlnT-e.P)*v;j[0][2]=(e.dP_dlnRho-e.P)*v;
  j[3][0]=(-e.E+2*e.dE_dlnT-e.d2E_dlnT2)/T;
  j[2][1]=(e.d2P_dlnT2-2*e.dP_dlnT+e.P)*v;
  j[1][2]=(e.d2P_dlnTdlnRho-e.dP_dlnT-e.dP_dlnRho+e.P)*v;
  j[0][3]=(e.d2P_dlnRho2-2*e.dP_dlnRho+e.P)*v;
  for(auto& row:j)for(auto& x:row)x/=ye;
  return j;
}
void validate(const PhaseCoordinates&q,HHePhase phase,const Composition&c,const HHePhaseOptions&o) {
  validate_proton_polarization(o.proton_polarization,o.hydrogen_freezing);
  if(o.dilute_hydrogen_band&&(!o.cold_trace_hydrogen||!o.trace_quantum_extension))
    throw std::domain_error("H/He phase: dilute hydrogen requires cold trace and quantum extensions");
  for(double x:q)if(!std::isfinite(x))throw std::domain_error("H/He phase: nonfinite state");
  const double T=std::exp(q[0]),rho=std::exp(q[1]);
  if(!(T>0&&std::isfinite(T)&&rho>=(hydrogen_freezing_enabled(o.hydrogen_freezing)?300.:1000.)&&std::isfinite(rho)
      &&q[2]>0&&q[2]<=(o.mixed_hydrogen_extension?(ocp_proton_reference(o.proton_polarization)?(hydrogen_freezing_enabled(o.hydrogen_freezing)?1.-1e-10:.80):.30):.20)
      &&q[3]>0&&q[4]>0&&q[4]<=hhe_comparison_maximum_metals&&c.X[2]>0))
    throw std::domain_error("H/He phase: outside dense trace-metal domain");
  // Cold interface closure: keep one continuous solid branch with extrapolated quantum fits.
  if(ion_mixture_phase_cold_interface&&T<35000)return;
  const double ln=q[1]+std::log(c.mu_elec_inv()/constants::amu);
  for(double A:{3.,4.}) {
    const auto p=io::plasma(q[0],ln,A,2.);
    if(!(p.rsi>=500&&p.rsi<=1.2e5&&p.tpt<=helium_isotope_quantum_bound(A,q[3],o.trace_quantum_extension,p.gami,o.crystal_quantum_extension)))
      throw std::domain_error("H/He phase: helium quantum fit domain");
  }
  const auto h=io::plasma(q[0],ln,1.,1.);
  // Same proton admission as the cold-He base used for both phase branches.
  static const ColdHeliumOptions limits{};
  double bound=q[2]<=o.ultratrace_hydrogen?
      trace_hydrogen_quantum_bound(limits.maximum_ultratrace_hydrogen_quantum,q[2],q[4],o.trace_quantum_extension,
          o.cold_trace_hydrogen,hhe_comparison_maximum_metals,o.dilute_hydrogen_band):
      q[2]<=limits.trace_hydrogen?dilute_hydrogen_band_bound(limits.maximum_trace_hydrogen_quantum,q[2],q[4],
          o.dilute_hydrogen_band,hhe_comparison_maximum_metals):
      limits.maximum_hydrogen_quantum;
  if(bound>4&&h.tpt>4) {
    const double lambda=constants::h/std::sqrt(2*std::numbers::pi*constants::amu*constants::kB*T);
    const double exchange=.5*rho*q[2]/constants::amu*lambda*lambda*lambda;
    const bool ext=o.bc22_proton_extension;
    const bool covered=proton_liquid_domain(h.rsi,h.gami,exchange,ext,o.proton_exchange_extension,o.hydrogen_freezing);
    if(q[2]>limits.trace_hydrogen&&!covered)
      throw std::domain_error("H/He phase: proton liquid extrapolation domain");
    if(ext&&covered)bound=std::max(bound,proton_liquid_quantum_ceiling(o.proton_exchange_extension,o.hydrogen_freezing));
  }
  if(h.tpt>bound)throw std::domain_error("H/He phase: proton quantum limit");
  const auto he=io::plasma(q[0],ln,4.,2.);
  // Above Gamma=200 the liquid is the C2 continuation (linear excess energy); it stays above the bcc
  // solid to Gamma~1000 and serves only as the supercooled comparison branch.
  if((phase==HHePhase::liquid&&he.gami>o.maximum_liquid_gamma)||(phase==HHePhase::solid&&he.gami<90))
    throw std::domain_error("H/He phase: phase coupling range");
}
} // namespace

static PhasePotential potential(const PhaseCoordinates&q,HHePhase phase,const HHePhaseOptions&o,bool difference) {
  Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[0]=q[2];c.X[1]=q[3];c.X[2]=1-q[2]-q[3]-q[4];c[Species::Zrest]=q[4];
  validate(q,phase,c,o);
  if(difference)validate(q,HHePhase::liquid,c,o);
  const double T=std::exp(q[0]),rho=std::exp(q[1]);
  const J lt=J::variable(q[0],0),lr=J::variable(q[1],1);
  const J x=J::variable(q[2],2),y=J::variable(q[3],3),z=J::variable(q[4],4),he4=1-x-y-z;
  const J ye=x+2*y/3+he4/2+gs98_ion_moment(1)*z;
  const J ln=lr+detail::log(ye/constants::amu),dt=lt-q[0],dn=ln-ln.value();
  J f;
  if(!difference) {
    const auto e=electron_jet(ElectronGas{}.eval_with_derivatives(T,rho,c),T,rho,c.mu_elec_inv());
    f=ye*lift(e,dt,dn);
    const auto ep=io::plasma(lt,ln,4.,2.);
    f=f+constants::R_gas*ye*io::excor7(ep.rs,ep.gami/std::pow(2.,5./3));
  }
  const auto add=[&](const J& fraction,double A,double charge) {
    const auto t=K::variable(q[0],0),n=K::variable(ln.value(),1);
    const auto p=io::plasma(t,n,A,charge);
    const auto ideal=(constants::R_gas/A)*io::ideal_ion(p);
    const auto liquid=[&] {
      const auto classical=(constants::R_gas/A)*io::classical_liquid(p,200.);
      auto value=detail::bc22_liquid_quantum_per_mass(q[0],ln.value(),A,charge);
      for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)value[i][j]+=classical.derivative({i,j});
      return value;
    };
    auto branch=phase==HHePhase::liquid?liquid():
      ion_ocp_solid_jet(q[0],ln.value(),A,charge,IonScreening::fitted_screening,true,o.hydrogen_freezing);
    if(ocp_proton_reference(o.proton_polarization) && charge==1. && phase==HHePhase::solid) {
      // Begin with the shared liquid reference. The optional crystal correction
      // retains its conditional melting curve and all composition derivatives.
      const auto hs=ion_ocp_solid_jet(q[0],ln.value(),A,charge,IonScreening::ocp,true,o.hydrogen_freezing);
      const auto l=liquid();
      const auto polarization=(constants::R_gas/A)*io::fscr_liquid(p);
      // Construct the intended solid directly. Subtracting the uncontinued
      // OCP liquid would leave a false thermal term above Gamma = 200.
      const auto correction=o.proton_polarization==ProtonPolarization::melting_matched?proton_crystal_screening_delta(q[0],ln.value()):HelmholtzJet{};
      for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
        branch[i][j]=hs[i][j]+polarization.derivative({i,j})+correction[i][j]-(difference?l[i][j]:0.);
    }
    if(difference) {
      if(!(ocp_proton_reference(o.proton_polarization) && charge==1.)) {
        const auto l=liquid();
        for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)branch[i][j]-=l[i][j];
      }
    }else {
      for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)branch[i][j]-=ideal.derivative({i,j});
    }
    f=f+fraction*lift(branch,dt,dn);
    if(!difference) {
      const J number=fraction/A;
      const J log_lambda=std::log(constants::h)-.5*(std::log(2*std::numbers::pi*A*constants::amu*constants::kB)+lt);
      f=f+constants::R_gas*number*(lr+std::log(constants::NA)+detail::log(number)+3*log_lambda-1);
    }
  };
  add(x,1,1);add(y,3,2);add(he4,4,2);
  for(const auto&m:gs98_metals)add(z*m.fraction,m.mass_number,m.charge);
  if(o.nonlinear_mixing) {
    const auto mixing=detail::hhe_mixing::corrections(T,rho,c);
    f=f+(difference?mixing[1]-mixing[0]:mixing[phase==HHePhase::liquid?0:1]);
  }
  if(o.solid_number_entropy&&phase==HHePhase::solid) {
    const J n=x+y/3+he4/4+gs98_ion_moment(0)*z,charge=ye/n;
    J entropy=x*detail::log(charge)+(y/3+he4/4)*detail::log(charge/2);
    for(const auto&m:gs98_metals)entropy=entropy+z*m.fraction/m.mass_number*detail::log(charge/m.charge);
    f=f+constants::R_gas*entropy;
  }
  f=f/constants::R_gas;PhasePotential result;result.value=f.value();result.has_third=true;
  for(unsigned i=0;i<5;++i) {
    J::Powers a{};++a[i];result.gradient[i]=f.derivative(a);
    for(unsigned j=0;j<5;++j) {
      auto b=a;++b[j];result.hessian[i][j]=f.derivative(b);
      for(unsigned k=0;k<5;++k){auto d=b;++d[k];result.third[i][j][k]=f.derivative(d);}
    }
  }
  return result;
}
PhasePotential hhe_phase_potential(const PhaseCoordinates&q,HHePhase phase,const HHePhaseOptions&o) {
  return potential(q,phase,o,false);
}
PhasePotential hhe_phase_difference(const PhaseCoordinates&q,const HHePhaseOptions&o) {
  return potential(q,HHePhase::solid,o,true);
}
} // namespace ember

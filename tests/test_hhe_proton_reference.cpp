// Sharing proton polarization changes only the screening term, including
// when the comparison liquid uses its strong-coupling continuation.
#include "ember/hhe_phase.hpp"
#include "ember/ion_phase.hpp"
#include "ember/detail/ion_mixture.hpp"
#include "ember/constants.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
using namespace ember;
int main(){int failures=0;std::cout<<std::setprecision(12);
 HHePhaseOptions o;o.ultratrace_hydrogen=1e-4;o.maximum_liquid_gamma=900.;o.bc22_proton_extension=true;o.proton_exchange_extension=true;o.cold_trace_hydrogen=true;o.dilute_hydrogen_band=true;o.trace_quantum_extension=true;o.crystal_quantum_extension=true;o.mixed_hydrogen_extension=true;
 for(double T:{12000.,9500.,8500.})for(double X:{1e-8,1e-5,1e-4})try {
  const double rho=1100.;Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;c.X[0]=X;c.X[1]=1e-5;c[Species::Zrest]=1e-12;c.X[2]=1-c.X[0]-c.X[1]-c.Z();
  const PhaseCoordinates q{std::log(T),std::log(rho),X,c.X[1],c.Z()};
  auto shared=o;shared.proton_polarization=ProtonPolarization::shared_liquid;
  const auto a=hhe_phase_potential(q,HHePhase::solid,shared),b=hhe_phase_potential(q,HHePhase::solid,o);
  const auto expected=detail::common_density_ion_jets(T,rho,c,10,[](double lt,double ln,double A,double Z){
   HelmholtzJet v{};if(Z!=1.)return v;
   auto l=ion_ocp_liquid_jet(lt,ln,A,Z,IonScreening::fitted_screening),l0=ion_ocp_liquid_jet(lt,ln,A,Z,IonScreening::ocp);
   auto s=ion_ocp_solid_jet(lt,ln,A,Z,IonScreening::fitted_screening,true),s0=ion_ocp_solid_jet(lt,ln,A,Z,IonScreening::ocp,true);
   for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)v[i][j]=(l[i][j]-l0[i][j])-(s[i][j]-s0[i][j]);return v;
  });
  double worst=0;
  auto check=[&](double got,double want){want/=constants::R_gas;worst=std::max(worst,std::abs(got-want)/std::max(1.,std::abs(want)));};
  check(a.value-b.value,expected[0][0][0]);check(a.gradient[2]-b.gradient[2],expected[1][0][0]);check(a.hessian[2][0]-b.hessian[2][0],expected[1][1][0]);check(a.hessian[2][1]-b.hessian[2][1],expected[1][0][1]);check(a.hessian[2][2]-b.hessian[2][2],expected[4][0][0]);
  if(worst>2e-7)++failures;
  std::cout<<T<<' '<<X<<' '<<worst<<'\n';
 }catch(const std::exception& e){++failures;std::cout<<T<<' '<<X<<" REFUSE "<<e.what()<<'\n';}
 std::cout<<"failures "<<failures<<'\n';return failures?1:0;
}

#include "ember/ion_quantum.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
using namespace ember;
int main() {
  auto mix=[](double x,double y,double z) {auto c=solar_scaled(x,z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;c.X[1]=y;c.X[2]-=y;return c;};
  auto c=mix(.7,.001,.02);double worst=0;const double h=1e-5;
  for(auto state:{std::array<double,2>{83060.,1.4},{83060.,5.},{150000.,20.},{30000.,.69},{22000.,.3}}) {
    const double T=state[0],rho=state[1];const auto f=ion_quantum_liquid_jets(T,rho,c);
    for(unsigned channel=0;channel<10;++channel) {
      const unsigned order=channel==0?0:channel<4?1:2;
      for(unsigned direction=0;direction<2;++direction) {
        const auto p=ion_quantum_liquid_jets(T*std::exp(direction==0?h:0),rho*std::exp(direction==1?h:0),c);
        const auto m=ion_quantum_liquid_jets(T*std::exp(direction==0?-h:0),rho*std::exp(direction==1?-h:0),c);
        for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j+order<3;++j) {
          const double fd=(p[channel][i][j]-m[channel][i][j])/(2*h);
          const double exact=f[channel][i+(direction==0)][j+(direction==1)];
          worst=std::max(worst,std::abs(fd-exact)/std::max(std::abs(f[0][0][0]),std::abs(exact)));
        }
      }
    }
  }
  auto cap=mix(.6999,9.454e-5,.02);const auto f=ion_quantum_liquid_jets(83060.,1.323,cap,1)[0];
  const double pressure=1.323*83060*f[0][1],cv=-(f[1][0]+f[2][0]);
  // These test the admitted formula, not the physical accuracy of full charges.
  // The equilibrium-ionization sensitivity and stellar comparison are recorded
  // in docs/results/solar_quantum_oct4.json.
  std::printf("worst_thermal_derivative_error %.9g\nquantum_pressure %.9g\nquantum_Cv %.9g\n",worst,pressure,cv);
  if(worst>2e-7 || !(pressure>0 && cv<0))return 1;
  bool rejected=false;try{(void)ion_quantum_liquid_jets(83060,100,cap);}catch(const std::domain_error&){rejected=true;}
  if(!rejected)return 2;
  for(auto outside:{mix(.65,.001,.02),mix(.70,.001,.04)}) {
    rejected=false;
    try{(void)ion_quantum_liquid_jets(30000,.7,outside);}catch(const std::domain_error&){rejected=true;}
    if(!rejected)return 3;
  }
  rejected=false;
  try{(void)ion_quantum_liquid_jets(19000,.7,cap);}catch(const std::domain_error&){rejected=true;}
  if(!rejected)return 4;
  return 0;
}

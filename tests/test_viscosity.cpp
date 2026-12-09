#include <numbers>
#include "ember/viscosity.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

int main() try {
  auto require=[](bool ok,const char* message) {if(!ok)throw std::runtime_error(message);};
  std::ifstream input(std::string(EMBER_TEST_DATA_DIR)+"/liquid_viscosity_reference.txt");
  require(bool(input),"missing independent viscosity reference");
  std::string line;int count=0;double worst=0,derivative_error=0;
  while(std::getline(input,line)) {
    if(line.empty()||line[0]=='#')continue;
    std::array<double,4> x{};double e,i,log;
    std::istringstream row(line);require(bool(row>>x[0]>>x[1]>>x[2]>>x[3]>>e>>i>>log),"bad viscosity reference");
    const auto r=ember::ocp_liquid_viscosity(x[0],x[1],x[2],x[3]);
    for(double error:{std::abs(r.value.electron/e-1),std::abs(r.value.ion_classical/i-1),
                      std::abs(r.value.coulomb_log/log-1)}) {
      worst=std::max(worst,error);require(error<2e-6,"independent viscosity quadrature mismatch");
    }
    for(int j=0;j<(x[2]==x[3]?2:4);++j) {
      const double h=1e-4;auto lo=x,hi=x;lo[j]*=std::exp(-h);hi[j]*=std::exp(h);
      const auto a=ember::ocp_liquid_viscosity(lo[0],lo[1],lo[2],lo[3]).value;
      const auto b=ember::ocp_liquid_viscosity(hi[0],hi[1],hi[2],hi[3]).value;
      const std::array<double,2> numerical{(b.electron-a.electron)/(2*h),(b.ion_classical-a.ion_classical)/(2*h)};
      for(int k=0;k<2;++k) {
        const double error=std::abs(numerical[k]-r.partials[k][j])/(k?i:e);
        derivative_error=std::max(derivative_error,error);require(error<2e-6,"viscosity derivative mismatch");
      }
    }
    ++count;
  }
  require(count==8,"incomplete viscosity reference");
  for(auto x:std::array<std::array<double,4>,4>{{{0,1000,1,1},{1e6,1,1,1},{1e4,1e6,6,12},{1e6,1e8,1,1}}}) {
    bool caught=false;try {ember::ocp_liquid_viscosity(x[0],x[1],x[2],x[3]);}
    catch(const std::exception&){caught=true;}
    require(caught,"invalid or unsupported viscosity state accepted");
  }
  const auto h=ember::ocp_liquid_viscosity(159000,911.7,1,1).value;
  require(h.electron>40*h.ion_classical && h.electron_electron_frequency<.002*h.electron_ion_frequency,
          "H-layer viscosity must be dominated by electron-ion scattering");
  {// Strong-coupling hold: helium at rho=2000, Gamma=200 and 150.
    const double rho=2000,A=4,Z=2,e2=4.80320471257e-10*4.80320471257e-10;
    const double radius=std::cbrt(3*A*1.66053906660e-24/(4*std::numbers::pi*rho));
    const double T200=Z*Z*e2/(radius*1.380649e-16*200),T150=T200*200/150;
    bool caught=false;try{ember::ocp_liquid_viscosity(T200,rho,Z,A);}catch(const std::domain_error&){caught=true;}
    require(caught,"Gamma=200 helium refused without the hold");
    double gamma=0;const auto held=ember::ocp_liquid_viscosity_held(T200,rho,Z,A,gamma).value;
    const auto edge=ember::ocp_liquid_viscosity(T200*200/174.9,rho,Z,A).value;
    require(std::abs(gamma/200-1)<1e-9 && std::abs(held.electron/edge.electron-1)<1e-9
            && std::abs(held.ion_classical/edge.ion_classical-1)<1e-9,
            "held viscosity is the Gamma=175 edge value");
    const std::array<double,4> state{T200,rho,Z,A};
    const auto response=ember::ocp_liquid_viscosity_held(T200,rho,Z,A,gamma);
    for(unsigned j=0;j<4;++j) {
      auto lo=state,hi=state;const double h=1e-5;lo[j]*=std::exp(-h);hi[j]*=std::exp(h);
      const auto a=ember::ocp_liquid_viscosity_held(lo[0],lo[1],lo[2],lo[3],gamma).value;
      const auto b=ember::ocp_liquid_viscosity_held(hi[0],hi[1],hi[2],hi[3],gamma).value;
      require(std::abs((b.electron-a.electron)/(2*h)-response.partials[0][j])/held.electron<2e-6
           && std::abs((b.ion_classical-a.ion_classical)/(2*h)-response.partials[1][j])/held.ion_classical<2e-6,
              "held viscosity derivatives include the moving anchor");
    }
    const auto plain=ember::ocp_liquid_viscosity(T150,rho,Z,A).value;
    const auto same=ember::ocp_liquid_viscosity_held(T150,rho,Z,A,gamma).value;
    require(gamma==0 && same.electron==plain.electron && same.ion_classical==plain.ion_classical,
            "hold leaves supported states unchanged");
    caught=false;try{ember::ocp_liquid_viscosity_held(1e6,1,1,1,gamma);}catch(const std::exception&){caught=true;}
    require(caught,"hold does not bypass other limits");
  }
  std::cout<<"quadrature error "<<worst<<", derivative error "<<derivative_error<<'\n';
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}

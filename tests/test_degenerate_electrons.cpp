#include "ember/detail/taylor3.hpp"
#include "ember/detail/degenerate_electrons.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
int main() {
  // Independent 90-digit evaluation of the closed Fermi integrals.
  const double reference[][3]={
    {0.0001,2.999999994642857e-09,1.999999992857143e-09},
    {0.01,2.9999464306546554e-05,1.9999285755949542e-05},
    {0.1,0.002994663584569036,0.001992898527519991},
    {0.3,0.026580595166819963,0.017450055724235056},
    {0.499999,0.07194072295075303,0.04609281858590409},
    {0.5,0.07194099950845306,0.046092989241441784},
    {0.500001,0.07194127606662393,0.04609315989722419},
    {1,0.26047516253740327,0.15373839983569176},
    {10,6.573969415813509,2.475906205307381}
  };
  double values=0,derivatives=0;
  using J=ember::detail::Taylor3<1>;
  for(const auto& row:reference) {
    const double x=row[0];const auto q=exp(J::variable(std::log(x),0));
    const auto e=ember::detail::degenerate_electron_energy(q);
    const auto p=ember::detail::degenerate_electron_pressure(q);
    values=std::max({values,std::abs(e.value()/row[1]-1),std::abs(p.value()/row[2]-1)});
    // d(E/N)/dlnp_F=3P/N and the compressibility of the filled Fermi sphere.
    derivatives=std::max({derivatives,std::abs(e.derivative({1})/(3*row[2])-1),
        std::abs(p.derivative({1})/(x*x/std::sqrt(1+x*x)-3*row[2])-1)});
  }
  std::printf("Fermi integral values %.3g; thermodynamic derivative identities %.3g\n",values,derivatives);
  return values<2e-13 && derivatives<2e-12?0:1;
}

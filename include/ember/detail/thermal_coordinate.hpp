#pragma once
#include "ember/eos.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <iomanip>

namespace ember::detail {
struct ThermalResidual {double energy,slope,tolerance;};
// Solve in ln T (or a common offset in ln T for a mixed region). The
// response supplies the energy residual, positive heat capacity and budget.
template<class Evaluate>
double thermal_root(double coordinate,Evaluate evaluate,std::size_t* iterations=nullptr,
    double stagnation_budget=0) {
  double lower=-std::numeric_limits<double>::infinity(),upper=-lower;
  double last_residual=0,last_tolerance=0;
  double best_coordinate=coordinate,best_residual=std::numeric_limits<double>::infinity();
  for(unsigned iteration=0;iteration<60;++iteration) {
    if(iterations)*iterations=iteration;
    const auto response=evaluate(coordinate);
    const double residual=response.energy,slope=response.slope,tolerance=response.tolerance;
    if(!(slope>0) || !std::isfinite(residual))throw std::domain_error("thermal coordinate is not monotone");
    last_residual=residual;last_tolerance=tolerance;
    if(std::abs(residual)<best_residual){best_residual=std::abs(residual);best_coordinate=coordinate;}
    if(std::abs(residual)<=tolerance)return coordinate;
    if(residual<0)lower=coordinate;else upper=coordinate;
    double next=coordinate-std::clamp(residual/slope,-.005,.005);
    if(next<=lower || next>=upper)next=.5*(lower+upper);
    if(!std::isfinite(next) || next==coordinate)break;
    coordinate=next;
  }
  // An EOS can have a finite representable energy spacing. A caller may
  // admit the closest value within its independently checked equation budget.
  if(stagnation_budget>0 && best_residual<=stagnation_budget)return best_coordinate;
  std::ostringstream reason;reason<<std::setprecision(8)
      <<"thermal coordinate inversion: coordinate="<<coordinate
      <<", energy residual="<<last_residual<<", tolerance="<<last_tolerance
      <<", bracket="<<upper-lower;
  throw std::runtime_error(reason.str());
}
// Invert E + P (v-v_previous) at fixed new density, retaining the EOS's
// narrow latent-heat interval. Domain failures remain failed stellar trials.
inline double temperature_at_thermal_energy(const Eos& eos,const Composition& c,
    double rho,double previous_rho,double target,double lnT,double energy_tolerance,
    std::size_t* iterations=nullptr,double stagnation_budget=0) {
  const double volume=1/rho-1/previous_rho;
  return thermal_root(lnT,[&](double x) {
    const double T=std::exp(x);const auto e=eos.eval(T,rho,c);
    const double roundoff=64*(std::nextafter(std::abs(e.E),std::numeric_limits<double>::infinity())-std::abs(e.E));
    return ThermalResidual{e.E+e.P*volume-target,e.cv*T+e.P*e.chiT*volume,
        std::max(roundoff,energy_tolerance)};
  },iterations,stagnation_budget);
}
} // namespace ember::detail

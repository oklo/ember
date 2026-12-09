#pragma once
#include "ember/model.hpp"
#include "ember/hydrogen_trace.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
namespace ember::driver {
// This limit concerns uniform composition, not thermal equilibrium or flux.
// All thermal/nuclear reservoir, EOS and transport checks remain separate.
inline bool pure_h_reservoir(const Composition& c) {
  return unresolved_hydrogen_trace(c);
}
inline double non_hydrogen_fraction(const Composition& c) {
  double other=0;
  for(std::size_t j=1;j<c.X.size();++j)other+=c.X[j];
  // Counting the CN ledger again is a conservative bound for both conventions.
  if(c.cn_molality)for(std::size_t j=0;j<3;++j)other+=mass_numbers[j+3]*(*c.cn_molality)[j];
  return other;
}
struct PureHReservoir {
  bool eligible{};
  double trace_mass_g{},inner_q{1};
  std::size_t cells{};
};
inline PureHReservoir pure_h_reservoir(const Model& m,double inventory_tolerance) {
  PureHReservoir r;
  if(m.size()<2 || m.comp.size()!=m.size() || m.m.size()!=m.size()
      || !m.valid_outer_mass() || m.envelope_mass<=0
      || !std::isfinite(inventory_tolerance) || inventory_tolerance<=0)return r;
  double maximum_trace=0;
  for(std::size_t i=m.size();i>0 && pure_h_reservoir(m.comp[i-1]);--i) {
    maximum_trace=std::max(maximum_trace,non_hydrogen_fraction(m.comp[i-1]));
    ++r.cells;r.inner_q=m.m[i-1]/m.M;
  }
  r.trace_mass_g=m.envelope_mass*maximum_trace;
  r.eligible=r.cells>=2 && r.trace_mass_g<=1e-3*inventory_tolerance*m.M;
  return r;
}
}

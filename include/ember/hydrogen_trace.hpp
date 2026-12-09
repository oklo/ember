#pragma once
#include "ember/composition.hpp"
#include <cmath>
#include <limits>

namespace ember {
// Precision limit for a dominant hydrogen background; stored traces are retained.
inline bool unresolved_hydrogen_trace(const Composition& c) {
  constexpr double limit=64*std::numeric_limits<double>::epsilon();
  if(c.basis!=AbundanceBasis::baryon_mass || !std::isfinite(c.sum())
      || std::abs(c.sum()-1)>limit || c.h1()<1-limit || c.h1()>1)return false;
  double other=0;
  for(std::size_t j=0;j<c.X.size();++j) {
    if(!std::isfinite(c.X[j]) || c.X[j]<0)return false;
    if(j!=static_cast<std::size_t>(Species::H1))other+=c.X[j];
  }
  if(other>limit)return false;
  if(c.cn_molality) {
    double cn=0;
    for(std::size_t j=0;j<3;++j) {
      if(!std::isfinite((*c.cn_molality)[j]) || (*c.cn_molality)[j]<0)return false;
      cn+=mass_numbers[j+3]*(*c.cn_molality)[j];
    }
    if(other+cn>limit)return false;
  }
  return true;
}
} // namespace ember

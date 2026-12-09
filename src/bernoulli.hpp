#pragma once
#include <cmath>

namespace ember::detail {
struct BernoulliValue { double value,derivative; };
// x/(exp(x)-1), with its derivative and without overflow at large drift.
inline BernoulliValue bernoulli(double x) {
  if(std::abs(x)<1e-5)return {1-x/2+x*x/12,-.5+x/6};
  if(x>0) {
    const double t=std::exp(-x),u=-std::expm1(-x);
    return {x*t/u,t*(u-x)/(u*u)};
  }
  const double u=std::expm1(x);
  return {x/u,(u-x*std::exp(x))/(u*u)};
}
}

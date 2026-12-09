#pragma once
#include <array>
#include <cmath>
#include <type_traits>

namespace ember::detail {
// Zero-temperature Fermi gas, per electron in units of m_e c^2. The small-x
// series integrate sqrt(1+p^2)-1 and p^4/sqrt(1+p^2), respectively. They avoid
// subtracting the rest energy and nearly equal terms in the pressure formula.
template<class S> double scalar_value(const S& x) {
  if constexpr(std::is_arithmetic_v<S>)return x;
  else return x.value();
}
template<class S> S degenerate_electron_energy(const S& x) {
  using std::sqrt;using std::log;
  const S x2=x*x;
  if(scalar_value(x)<=.5) {
    static constexpr auto coefficients=[] {
      std::array<double,24> a{};double b=1;
      for(int k=1;k<=24;++k){b*=(1.5-k)/k;a[k-1]=3*b/(2*k+3);}
      return a;
    }();
    S p(coefficients.back());
    for(int k=22;k>=0;--k)p=coefficients[k]+x2*p;
    return x2*p;
  }
  const S r=sqrt(1+x2);
  return 3*(x*(2*x2+1)*r-log(x+r))/(8*x*x2)-1;
}
template<class S> S degenerate_electron_pressure(const S& x) {
  using std::sqrt;using std::log;
  const S x2=x*x;
  if(scalar_value(x)<=.5) {
    static constexpr auto coefficients=[] {
      std::array<double,24> a{};double b=1;
      for(int k=0;k<24;++k){if(k)b*=(-.5-(k-1))/k;a[k]=b/(2*k+5);}
      return a;
    }();
    S p(coefficients.back());
    for(int k=22;k>=0;--k)p=coefficients[k]+x2*p;
    return x2*p;
  }
  const S r=sqrt(1+x2);
  return (x*(2*x2-3)*r+3*log(x+r))/(8*x*x2);
}
} // namespace ember::detail

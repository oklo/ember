#pragma once
#include <algorithm>
#include <limits>

namespace ember {
// FreeEOS-assessed H-rich pressure-ionization range, shared by transport
// providers. Infinity means this range supplies no extension. Each provider
// retains its other material, source and transport-error checks.
inline double ionized_hydrogen_temperature_floor(double rho,double X,double Z) {
  if(!(rho>=600. && X>=.99 && Z>=0. && Z<=1e-8))
    return std::numeric_limits<double>::infinity();
  return std::max(7e4,9.5e4-25.*rho);
}
// CMS2019 uses the fully ionized EOS above rho=100 for helium and 10
// for hydrogen. Keep a factor-three density margin for the low-metal
// mixture. This checks charge state only: each caller must retain its EOS,
// quantum, liquid-phase and transport-uncertainty limits.
inline bool pressure_ionized_hhe(double rho,double Z) {
  return rho>=300. && Z>=0. && Z<=1e-8;
}
} // namespace ember

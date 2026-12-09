#pragma once
#include "ember/atmosphere.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ember {
// Two fixed-pressure families share a physical matching level. The overlap
// blends log temperature and log depth, including the weight derivative.
class PressureAtmosphereOverlap final : public Atmosphere {
public:
  PressureAtmosphereOverlap(const PressureDensity& eos,const Atmosphere& cool,
      const Atmosphere& warm,double low_Teff,double high_Teff)
      :eos_(eos),cool_(cool),warm_(warm),lo_(std::log(low_Teff)),hi_(std::log(high_Teff)) {
    if(!(low_Teff>0 && high_Teff>low_Teff && std::isfinite(hi_)))
      throw std::invalid_argument("pressure atmosphere overlap: invalid temperature interval");
  }
  AtmosphereState eval(double teff,double gravity,const Composition& c) const override {
    if(!(teff>0) || !std::isfinite(teff))
      throw std::domain_error("pressure atmosphere overlap: invalid effective temperature");
    const double x=std::log(teff);
    if(x<=lo_)return cool_.eval(teff,gravity,c);
    if(x>=hi_)return warm_.eval(teff,gravity,c);
    const auto a=cool_.eval(teff,gravity,c),b=warm_.eval(teff,gravity,c);
    if(!(a.Pgas>0 && b.Pgas>0 && std::abs(a.Pgas/b.Pgas-1)<1e-12
         && a.T>0 && b.T>0 && a.depth>0 && b.depth>0
         && std::isnan(a.tau) && std::isnan(b.tau)))
      throw std::domain_error("pressure atmosphere overlap: different matching conditions");
    const double u=(x-lo_)/(hi_-lo_),w=u*u*u*(10+u*(-15+6*u));
    const double dw=30*u*u*(1-u)*(1-u)/(hi_-lo_);
    const auto mix=[&](double p,double q){return (1-w)*p+w*q;};
    AtmosphereState s;
    s.T=std::exp(mix(std::log(a.T),std::log(b.T)));
    s.depth=std::exp(mix(std::log(a.depth),std::log(b.depth)));
    s.Pgas=a.Pgas;
    const double prad=constants::a_rad*std::pow(s.T,4)/3;
    s.P=s.Pgas+prad;s.tau=std::numeric_limits<double>::quiet_NaN();
    s.dlnT_dlnTeff=mix(a.dlnT_dlnTeff,b.dlnT_dlnTeff)+dw*std::log(b.T/a.T);
    s.dlnT_dlng=mix(a.dlnT_dlng,b.dlnT_dlng);
    s.dlnP_dlnTeff=4*prad/s.P*s.dlnT_dlnTeff;
    s.dlnP_dlng=4*prad/s.P*s.dlnT_dlng;
    s.rho=eos_.rho_from_PT(s.T,s.P,c,a.rho);
    return s;
  }
  const char* name() const override{return "fixed-pressure warm/cool atmosphere overlap";}
private:
  const PressureDensity& eos_;const Atmosphere& cool_;const Atmosphere& warm_;
  double lo_,hi_;
};
} // namespace ember

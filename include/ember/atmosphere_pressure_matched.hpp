#pragma once
// Optional pressure-matched outer boundary (experimental; not a default).
//
// It supplies T at a fixed gas pressure (for example 100 bar) from an external
// atmosphere family, together with the geometric depth of that level below the
// photosphere (T = Teff). The native envelope starts its inward integration at
// r = R - depth (AtmosphereState::depth). The table records:
//   EMBER_PRESSURE_MATCHED_ATMOSPHERE 1
//   scenario <name>
//   pressure_cgs <P>
//   composition <X> <Z> <tolerance X> <tolerance Z>
//   log_teff <n> values...      (strictly increasing)
//   log_g <m> values...         (strictly increasing)
//   data                        n*m rows, Teff-major: log10 T(P), depth_cm
//
// Photosphere convention: the depth is measured from the layer of the
// published profile where T = Teff down to the fixed pressure. The mass above
// the matching level, 4 pi r^2 P / g in the plane-parallel limit, is added to
// the native envelope's mass-from-surface coordinate (see envelope_atmosphere).
// Interpolation is monotone piecewise-cubic Hermite in
// log Teff and then log g, for log T and ln depth. Each one-dimensional pass is
// C1 at its nodes; sequential slope limiting can introduce derivative kinks
// away from nodes as the other coordinate varies. Practical derivative tests are in
// tests/test_pressure_matched_atmosphere.cpp. Values outside the
// table, or a composition outside the stated tolerance, throw; there is no
// extrapolation and no silent fallback. The fixed pressure is a pressure
// level, not an optical depth: tau is reported as NaN.
#include "ember/atmosphere.hpp"
#include "ember/eos.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <utility>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ember {

namespace pressure_matched_detail {
// Weighted-harmonic monotone slopes with bounded endpoint slopes.
inline std::vector<double> pchip_slopes(const std::vector<double>& x,const std::vector<double>& y) {
  const std::size_t n=x.size();std::vector<double> d(n,0),h(n-1),s(n-1);
  for(std::size_t i=0;i+1<n;++i){h[i]=x[i+1]-x[i];s[i]=(y[i+1]-y[i])/h[i];}
  if(n==2){d[0]=d[1]=s[0];return d;}
  for(std::size_t i=1;i+1<n;++i) {
    if(s[i-1]*s[i]<=0){d[i]=0;continue;}
    const double w1=2*h[i]+h[i-1],w2=h[i]+2*h[i-1];
    d[i]=(w1+w2)/(w1/s[i-1]+w2/s[i]);
  }
  auto end=[&](double h0,double h1,double s0,double s1) {
    double v=((2*h0+h1)*s0-h0*s1)/(h0+h1);
    if(v*s0<=0)v=0;else if(s0*s1<=0 && std::abs(v)>std::abs(3*s0))v=3*s0;
    return v;
  };
  d[0]=end(h[0],h[1],s[0],s[1]);d[n-1]=end(h[n-2],h[n-3],s[n-2],s[n-3]);
  return d;
}
// Value and derivative of the Hermite cubic at q.
inline std::pair<double,double> pchip_eval(const std::vector<double>& x,const std::vector<double>& y,
                                           const std::vector<double>& d,double q) {
  std::size_t i=0;while(i+2<x.size() && q>x[i+1])++i;
  const double h=x[i+1]-x[i],t=(q-x[i])/h,t2=t*t,t3=t2*t;
  const double h00=2*t3-3*t2+1,h10=t3-2*t2+t,h01=-2*t3+3*t2,h11=t3-t2;
  const double v=h00*y[i]+h10*h*d[i]+h01*y[i+1]+h11*h*d[i+1];
  const double dv=((6*t2-6*t)*y[i]+(3*t2-4*t+1)*h*d[i]+(-6*t2+6*t)*y[i+1]+(3*t2-2*t)*h*d[i+1])/h;
  return {v,dv};
}
} // namespace pressure_matched_detail

class PressureMatchedAtmosphere final : public Atmosphere {
 public:
  PressureMatchedAtmosphere(const PressureDensity& eos,const std::string& path):eos_(eos) {
    std::ifstream in(path);std::string word;int version{};
    if(!(in>>word>>version) || word!="EMBER_PRESSURE_MATCHED_ATMOSPHERE" || version!=1)
      throw std::runtime_error("pressure-matched atmosphere: bad header in "+path);
    auto key=[&](const char* k){if(!(in>>word) || word!=k)throw std::runtime_error(std::string("pressure-matched atmosphere: expected ")+k);};
    key("scenario");in>>scenario_;key("pressure_cgs");in>>pressure_;
    key("composition");in>>X_>>Z_>>tolX_>>tolZ_;
    if(!in || !std::isfinite(X_+Z_+tolX_+tolZ_) || X_<0 || Z_<0 || X_+Z_>1
        || tolX_<0 || tolZ_<0)
      throw std::runtime_error("pressure-matched atmosphere: invalid composition tolerance");
    auto axis=[&](const char* k,std::vector<double>& a) {
      key(k);std::size_t n{};in>>n;if(!in || n<3 || n>1000)throw std::runtime_error("pressure-matched atmosphere: axis size");
      a.resize(n);for(auto& v:a)if(!(in>>v) || !std::isfinite(v))
        throw std::runtime_error("pressure-matched atmosphere: nonfinite axis");
      for(std::size_t i=1;i<n;++i)if(!(a[i]>a[i-1]))throw std::runtime_error("pressure-matched atmosphere: axis not increasing");
    };
    axis("log_teff",lte_);axis("log_g",lg_);key("data");
    lt_.values.assign(lg_.size(),std::vector<double>(lte_.size()));ld_.values=lt_.values;
    for(std::size_t i=0;i<lte_.size();++i)for(std::size_t j=0;j<lg_.size();++j) {
      double t{},d{};in>>t>>d;
      if(!in || !std::isfinite(t) || !std::isfinite(d) || !(d>0))throw std::runtime_error("pressure-matched atmosphere: bad data row");
      lt_.values[j][i]=t;ld_.values[j][i]=std::log(d);
    }
    for(auto* field:{&lt_,&ld_})for(const auto& column:field->values)
      field->slopes.push_back(pressure_matched_detail::pchip_slopes(lte_,column));
    if(in>>word)throw std::runtime_error("pressure-matched atmosphere: trailing data");
    if(!(pressure_>0) || !std::isfinite(pressure_))throw std::runtime_error("pressure-matched atmosphere: bad pressure");
    name_="pressure-matched external boundary ("+scenario_+") at P="+std::to_string(pressure_)+" dyn/cm2";
  }
  AtmosphereState eval(double Teff,double gravity,const Composition& c) const override {
    if(!std::isfinite(c.sum()) || std::abs(c.sum()-1)>1e-10)
      throw std::domain_error("pressure-matched atmosphere: invalid composition");
    for(double fraction:c.X)if(!std::isfinite(fraction) || fraction<0)
      throw std::domain_error("pressure-matched atmosphere: invalid abundance");
    const double x=std::log10(Teff),y=std::log10(gravity);
    if(!(x>=lte_.front() && x<=lte_.back() && y>=lg_.front() && y<=lg_.back()))
      throw std::domain_error("pressure-matched atmosphere: (Teff, g) outside "+scenario_+" table");
    if(std::abs(c.X[0]-X_)>tolX_ || std::abs(c.Z()-Z_)>tolZ_)
      throw std::domain_error("pressure-matched atmosphere: composition outside the declared proxy tolerance");
    const auto [t,dtdx,dtdy]=interp(lt_,x,y);
    const double ld=value(ld_,x,y);
    AtmosphereState s;
    s.T=std::pow(10.,t);s.Pgas=pressure_;
    s.P=s.Pgas+constants::a_rad*std::pow(s.T,4)/3;
    s.rho=eos_.rho_from_PT(s.T,s.P,c);
    s.tau=std::numeric_limits<double>::quiet_NaN();
    s.depth=std::exp(ld);
    // d ln T / d ln Teff = d log T / d log Teff. Pgas is fixed, so the total
    // pressure varies only through radiation: dlnP = (4 Prad / P) dlnT.
    const double frad=4*(s.P-s.Pgas)/s.P;
    s.dlnT_dlnTeff=dtdx;s.dlnT_dlng=dtdy;s.dlnP_dlnTeff=frad*dtdx;s.dlnP_dlng=frad*dtdy;
    return s;
  }
  const char* name() const override {return name_.c_str();}
  double pressure() const {return pressure_;}
 private:
  // Tensor PCHIP: along log Teff at every log g node, then along log g. PCHIP
  // slopes depend nonlinearly on the data, so the log Teff derivative is taken
  // of the interpolant itself (centred difference).
  struct Field {std::vector<std::vector<double>> values,slopes;};
  double value(const Field& f,double x,double y,double* dy=nullptr) const {
    std::vector<double> v(lg_.size());
    for(std::size_t j=0;j<lg_.size();++j) {
      v[j]=pressure_matched_detail::pchip_eval(lte_,f.values[j],f.slopes[j],x).first;
    }
    const auto r=pressure_matched_detail::pchip_eval(lg_,v,pressure_matched_detail::pchip_slopes(lg_,v),y);
    if(dy)*dy=r.second;
    return r.first;
  }
  std::array<double,3> interp(const Field& f,double x,double y) const {
    double dy{};const double val=value(f,x,y,&dy);
    const double h=1e-6,lo=std::max(x-h,lte_.front()),hi=std::min(x+h,lte_.back());
    const double dx=(value(f,hi,y)-value(f,lo,y))/(hi-lo);
    return {val,dx,dy};
  }
  const PressureDensity& eos_;
  std::string scenario_,name_;
  double pressure_{},X_{},Z_{},tolX_{},tolZ_{};
  std::vector<double> lte_,lg_;
  Field lt_,ld_;
};

} // namespace ember

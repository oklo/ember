#pragma once
#include "ember/conduction.hpp"
#include "ember/ionized_hydrogen_domain.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <string>

namespace ember {

// Density continuation of radiative opacity, only where electron conduction
// makes the declared opacity uncertainty a small heat-transport term.
// The overlap stays within the source support; missing source cells still reject.
class ConductiveInteriorOpacity final : public Opacity {
public:
  static constexpr double anchor_density=8500., full_density=9500.;
  static constexpr double minimum_temperature=8e5, full_temperature=3.4e6,
      source_temperature=3.6e6, maximum_density=1e6;
  static constexpr double uncertainty_factor=10.;
  // The microscopic heat law and the tabulated conduction reference differ.
  // Cold-profile comparisons give microscopic/reference conductivity ratios
  // down to 0.256. Use one quarter of the reference in this admission bound;
  // this is a measured range, not a guarantee outside the assessed conditions.
  static constexpr double conductivity_margin=4.;

  struct Domain {
    double anchor{anchor_density},full{full_density},minimum_T{minimum_temperature},
        full_T{full_temperature},source_T{source_temperature},maximum_rho{maximum_density};
    double minimum_X{},maximum_Z{1.},uncertainty{uncertainty_factor};
    // Optional lower-temperature overlap with the supported radiative source.
    double cold_source_T{},cold_full_T{};
    // Optional composition overlap; zero preserves the older selection rule.
    double full_X{};
    // Optional upper join in the radiative source coordinate
    // log R = log10(rho) - 3 log10(T/1e6), instead of fixed temperatures.
    double source_logR{},full_logR{};
    // Colder, nearly pure hydrogen may be assessed separately from H/He mixtures.
    double trace_hydrogen_minimum_T{};
    // Pressure ionization permits a separately assessed dense, H-rich range.
    double dense_hydrogen_minimum_T{},dense_hydrogen_minimum_rho{},dense_hydrogen_minimum_X{};
    // Denser H/He mixtures retain pressure ionization at lower temperatures.
    double dense_mixture_minimum_T{},dense_mixture_minimum_rho{};
    // Shared density-dependent H-rich ionization range.
    bool dense_hydrogen_corridor=false;
  };
  static Domain hydrogen_envelope_domain() {
    // At rho <= 1000 the entire 700–800 kK overlap lies below log R=3.5.
    // A 550–600 kK overlap can ask for the old source beyond that edge.
    // Finish the composition join below the source's atomic X=.75 boundary,
    // including the conversion from baryonic H/He fractions.
    return {180.,190.,2e5,7e5,8e5,1000.,.70,1e-8,100.,3e5,3.2e5,.745};
  }

  static Domain ionized_hydrogen_envelope_domain() {
    auto domain=hydrogen_envelope_domain();
    domain.maximum_rho=1e5;
    domain.minimum_T=1e5;
    domain.trace_hydrogen_minimum_T=3e4;
    domain.dense_hydrogen_minimum_T=8.5e4;
    domain.dense_hydrogen_minimum_rho=500.;
    domain.dense_hydrogen_minimum_X=.99;
    domain.dense_hydrogen_corridor=true;
    domain.dense_mixture_minimum_T=7e4;
    domain.dense_mixture_minimum_rho=1000.;
    // Below log T = 5.7 the radiative source is the warm/bridge blend, whose ATOMIC bridge is supported
    // only to log rho = 2.4 there (log rho = log R + 3 log10(T/1e6)). The part of this overlap that still
    // reads the source at the actual state (log R < full_logR) must stay inside it up to log T = 5.7:
    // full_logR <= 3.3, kept at 3.25 for the interpolation stencil.
    domain.source_logR=3.0;domain.full_logR=3.25;
    // Direct ionized conduction remains active below 300 kK. Returning to
    // the unextended radiative table there can leave its density support.
    // The lower-density mixture keeps a 100 kK floor. Direct H-layer
    // charge and conductivity checks also support 64 kK when H >= 0.9999
    // and Z <= 1e-8; other material and source bounds remain independent.
    // At rho >= 500, source ionization supports X >= .99 down to 85 kK.
    // The shared H-rich floor falls from 80 kK at rho=600 to 70 kK at
    // rho=1000; direct source checks support this intermediate range.
    // At rho >= 1000, dense-mixture checks support 70 kK; metal ionization
    // and mixture conductivity retain their documented approximations.
    // The source anchors and local heat-transport bound still apply.
    // Keep the contribution bound and explicit lower temperature limit.
    domain.cold_source_T=0;domain.cold_full_T=0;
    // The same fully ionized, low-metal H/He layer becomes helium-rich at
    // depth. Admission depends on radiative heat transport, not hydrogen
    // abundance; both source anchors and the uncertainty bound still apply.
    domain.minimum_X=0;domain.full_X=0;
    // Use the same metal range as the radiative source. Its actual anchor
    // coverage and the local heat-transport bound remain required, including
    // the source conversion between baryonic and atomic mass fractions.
    domain.maximum_Z=.16;
    return domain;
  }

  ConductiveInteriorOpacity(const Opacity& source,const Conduction& conduction,
      double maximum_transport_uncertainty=.001,double opacity_scale=1.)
      : ConductiveInteriorOpacity(source,conduction,maximum_transport_uncertainty,opacity_scale,Domain{}) {}

  ConductiveInteriorOpacity(const Opacity& source,const Conduction& conduction,
      double maximum_transport_uncertainty,double opacity_scale,Domain domain)
      : source_(source),conduction_(conduction),limit_(maximum_transport_uncertainty),scale_(opacity_scale),domain_(domain) {
    if(source.includes_conduction() || !std::isfinite(limit_+scale_) || limit_<=0 || limit_>.01
        || !(domain_.anchor>0 && domain_.full>domain_.anchor && domain_.maximum_rho>=domain_.full
             && domain_.minimum_T>0 && domain_.full_T>domain_.minimum_T && domain_.source_T>domain_.full_T
             && domain_.minimum_X>=0 && domain_.minimum_X<=1 && domain_.maximum_Z>=0 && domain_.maximum_Z<=1
             && (domain_.full_X==0 || (domain_.full_X>domain_.minimum_X && domain_.full_X<=1))
             && ((domain_.source_logR==0 && domain_.full_logR==0)
                 || (std::isfinite(domain_.source_logR+domain_.full_logR)
                     && domain_.full_logR>domain_.source_logR))
             && (domain_.trace_hydrogen_minimum_T==0
                 || (domain_.trace_hydrogen_minimum_T>0
                     && domain_.trace_hydrogen_minimum_T<=domain_.minimum_T))
             && (domain_.dense_hydrogen_minimum_T==0
                 || (domain_.dense_hydrogen_minimum_T>0
                     && domain_.dense_hydrogen_minimum_T<=domain_.minimum_T
                     && domain_.dense_hydrogen_minimum_rho>=domain_.full
                     && domain_.dense_hydrogen_minimum_rho<=domain_.maximum_rho
                     && domain_.dense_hydrogen_minimum_X>=0
                     && domain_.dense_hydrogen_minimum_X<=1))
             && (domain_.dense_mixture_minimum_T==0
                 || (domain_.dense_mixture_minimum_T>0
                     && domain_.dense_mixture_minimum_T<=domain_.minimum_T
                     && domain_.dense_mixture_minimum_rho>=domain_.full
                     && domain_.dense_mixture_minimum_rho<=domain_.maximum_rho))
             && domain_.uncertainty>=1 && domain_.uncertainty<=100
             && ((domain_.cold_source_T==0 && domain_.cold_full_T==0)
                 || (domain_.cold_source_T>=domain_.minimum_T
                     && domain_.cold_full_T>domain_.cold_source_T
                     && domain_.cold_full_T<domain_.full_T)))
        || scale_<1/domain_.uncertainty || scale_>domain_.uncertainty)
      throw std::invalid_argument("ConductiveInteriorOpacity: invalid radiative continuation");
  }

  OpacityState eval(double T,double rho,const Composition& c) const override {
    const bool coordinate_join=domain_.full_logR>domain_.source_logR;
    const double logR=coordinate_join?std::log10(rho)-3*std::log10(T/1e6):0.;
    if(rho<=domain_.anchor || (coordinate_join?logR<=domain_.source_logR:T>=domain_.source_T)
        || T<=domain_.cold_source_T
        || c.h1()<domain_.minimum_X || c.Z()>domain_.maximum_Z)
      return hot_dense(T,rho,c);
    double wx=1.,dwx=0.;
    if(domain_.full_X>0) {
      const double width=domain_.full_X-domain_.minimum_X;
      const auto composition=ramp((c.h1()-domain_.minimum_X)/width);
      wx=composition.first;dwx=composition.second/width;
      if(wx==0)return source_.eval(T,rho,c);
    }
    double minimum_T=domain_.trace_hydrogen_minimum_T>0
        && c.h1()>=.9999 && c.Z()<=1e-8
        ?domain_.trace_hydrogen_minimum_T:domain_.minimum_T;
    if(domain_.dense_hydrogen_minimum_T>0 && rho>=domain_.dense_hydrogen_minimum_rho
        && c.h1()>=domain_.dense_hydrogen_minimum_X && c.Z()<=1e-8)
      minimum_T=std::min(minimum_T,domain_.dense_hydrogen_minimum_T);
    if(domain_.dense_hydrogen_corridor) {
      if(pressure_ionized_hhe(rho,c.Z()))minimum_T=0;
      minimum_T=std::min(minimum_T,ionized_hydrogen_temperature_floor(rho,c.h1(),c.Z()));
      // Pressure-ionized H with at most 0.1% helium. The charge of that
      // trace helium is approximate; the independent source anchors and
      // radiative heat-transport uncertainty bound remain mandatory.
      if(rho>=600 && rho<=1000 && c.h1()>=.999 && c.Z()<=1e-8)
        minimum_T=std::min(minimum_T,5e4);
    }
    if(domain_.dense_mixture_minimum_T>0 && rho>=domain_.dense_mixture_minimum_rho)
      minimum_T=std::min(minimum_T,domain_.dense_mixture_minimum_T);
    // Direct charge checks support the dense He/GS98 core to 50 kK:
    // rho>=1e4, X<=.001, Y3<=.01, Z<=.16. Retain the source anchors and
    // radiative heat-transport bound; this does not change conductivity.
    if(domain_.dense_hydrogen_corridor && rho>=1e4 && c.h1()<=.001 && c.X[1]<=.01)
      minimum_T=std::min(minimum_T,5e4);
    if(!(T>=minimum_T && rho<=domain_.maximum_rho)) {
      std::ostringstream why;
      why<<"ConductiveInteriorOpacity: outside selected temperature/density bounds: "
          <<std::scientific<<std::setprecision(3)<<"T="<<T<<", rho="<<rho
          <<", X="<<c.h1()<<", Z="<<c.Z()<<"; minimum T="<<minimum_T
          <<", maximum rho="<<domain_.maximum_rho;
      throw std::domain_error(why.str());
    }
    const double conduction_opacity=conduction_.eval(T,rho,c).kappa;
    // Infinite conductive opacity means that this heat channel is disabled.
    // It cannot justify an extrapolation, but the original radiative source
    // remains usable within its own domain (and still rejects outside it).
    if(std::isinf(conduction_opacity) && conduction_opacity>0)
      return source_.eval(T,rho,c);
    constexpr double h=.05;
    const auto a=source_.eval(T,domain_.anchor,c);
    const auto b=source_.eval(T,domain_.anchor*std::exp(-h),c);
    const double x=std::log(rho/domain_.anchor),slope=std::log(a.kappa/b.kappa)/h;
    const double nominal=a.kappa*std::exp(slope*x);
    const double kc=conductivity_margin*conduction_opacity;
    if(!(nominal>0 && std::isfinite(nominal) && kc>0 && std::isfinite(kc))) {
      std::ostringstream why;why<<std::scientific<<std::setprecision(3)
          <<"ConductiveInteriorOpacity: invalid anchor or conductivity at T="<<T
          <<", rho="<<rho<<", X="<<c.h1()<<", Z="<<c.Z()
          <<"; anchor="<<a.kappa<<", lower_anchor="<<b.kappa
          <<", continued="<<nominal<<", conduction="<<kc;
      throw std::domain_error(why.str());
    }
    double nominal_blend=nominal;

    OpacityState out{nominal*scale_,a.dlnk_dlnT+x*(a.dlnk_dlnT-b.dlnk_dlnT)/h,slope,
      a.dlnk_dX+x*(a.dlnk_dX-b.dlnk_dX)/h,
      a.dlnk_dZ+x*(a.dlnk_dZ-b.dlnk_dZ)/h,
      a.dlnk_dY3+x*(a.dlnk_dY3-b.dlnk_dY3)/h};
    const double width=std::log(domain_.full/domain_.anchor);
    const auto [wr,dwr]=ramp(x/width);
    const double twidth=std::log(domain_.source_T/domain_.full_T);
    const auto upper=coordinate_join
        ?ramp((logR-domain_.source_logR)/(domain_.full_logR-domain_.source_logR))
        :ramp(std::log(domain_.source_T/T)/twidth);
    const double wt=upper.first;
    const double upper_derivative=coordinate_join
        ?upper.second/((domain_.full_logR-domain_.source_logR)*std::log(10.)):0.;
    const double dwtT=coordinate_join?-3*upper_derivative:-upper.second/twidth;
    const double dwtR=upper_derivative;
    double wc=1.,dwc=0.;
    if(domain_.cold_source_T>0) {
      const double cold_width=std::log(domain_.cold_full_T/domain_.cold_source_T);
      const auto cold=ramp(std::log(T/domain_.cold_source_T)/cold_width);
      wc=cold.first;dwc=cold.second/cold_width;
    }
    const double w=wr*wt*wc*wx;
    const double dwT=wx*wr*(wt*dwc+wc*dwtT);
    const double dwR=wx*wc*(wt*dwr/width+wr*dwtR);
    const double dwX=wr*wt*wc*dwx;
    if(w<1.) {
      const auto old=source_.eval(T,rho,c);
      nominal_blend=std::exp((1-w)*std::log(old.kappa)+w*std::log(nominal));
      const double contrast=std::log(out.kappa/old.kappa);
      out.kappa=std::exp(std::log(old.kappa)+w*contrast);
      out.dlnk_dlnT=(1-w)*old.dlnk_dlnT+w*out.dlnk_dlnT+dwT*contrast;
      out.dlnk_dlnRho=(1-w)*old.dlnk_dlnRho+w*out.dlnk_dlnRho+dwR*contrast;
      out.dlnk_dX=(1-w)*old.dlnk_dX+w*out.dlnk_dX+dwX*contrast;
      out.dlnk_dZ=(1-w)*old.dlnk_dZ+w*out.dlnk_dZ;
      out.dlnk_dY3=(1-w)*old.dlnk_dY3+w*out.dlnk_dY3;
    }
    if(!(out.kappa>0 && std::isfinite(out.kappa+out.dlnk_dlnT+out.dlnk_dlnRho)))
      throw std::domain_error("ConductiveInteriorOpacity: invalid radiative response");
    // The unknown continued opacity enters log(kappa) with weight w. Lowering
    // it by the selected uncertainty factor changes total conductivity by
    // this fraction, exactly. The
    // supported part of the overlap carries no extrapolation uncertainty.
    const double bound=std::expm1(w*std::log(domain_.uncertainty))*kc/(kc+nominal_blend);
    if(!(bound<=limit_))
      throw std::domain_error("ConductiveInteriorOpacity: radiation uncertainty="+std::to_string(bound)
          +" exceeds selected heat fraction at T="+std::to_string(T)+", rho="+std::to_string(rho));
    calls_.fetch_add(1,std::memory_order_relaxed);
    double previous=maximum_.load(std::memory_order_relaxed);
    while(previous<bound && !maximum_.compare_exchange_weak(previous,bound,std::memory_order_relaxed)) {}
    return out;
  }

  // The physical uncertainty test depends on density; retaining the source
  // interval here gives constrained atmosphere solvers a guaranteed range.
  std::optional<DensityRange> density_range(double T,const Composition& c) const override {
    return source_.density_range(T,c);
  }
  const char* name() const override {return "radiative density continuation in a conductive interior";}
  std::size_t continued_evaluations() const {return calls_.load(std::memory_order_relaxed);}
  double maximum_transport_uncertainty() const {return maximum_.load(std::memory_order_relaxed);}

private:
  // v2 (solar-grid-v2-dec07): the hot radiative source ends at rho = 1e5 g/cm3. Helium cores of
  // 0.18-0.30 Msun exceed it near 2e7 K (0.22 Msun, Dec 8). Above 8e4 continue the source log-linearly
  // in density from its value and slope at 8e4, blended in over 8e4-9.5e4. Electron scattering and
  // free-free vary smoothly there and conduction carries a comparable or larger share of the heat.
  // v2: the hot source also ends at log T = 7.3657 (2.32e7 K); the same cores pass it. Above 2.25e7 K
  // continue as a power law in T at fixed density from the value and slope at 2.25e7 K, to 6e7 K.
  OpacityState hot(double T,double rho,const Composition& c) const {
    constexpr double top=2.25e7;
    if(!(T>top && T<=6e7))return source_.eval(T,rho,c);
    auto s=source_.eval(top,rho,c);
    s.kappa*=std::exp(s.dlnk_dlnT*std::log(T/top));
    return s;
  }
  OpacityState hot_dense(double T,double rho,const Composition& c) const {
    constexpr double anchor=8e4,full=9.5e4,h=.05;
    if(!(rho>anchor && rho<=1e6))return hot(T,rho,c);
    const auto a=hot(T,anchor,c),b=hot(T,anchor*std::exp(-h),c);
    const double x=std::log(rho/anchor),slope=std::log(a.kappa/b.kappa)/h,width=std::log(full/anchor);
    OpacityState out{a.kappa*std::exp(slope*x),a.dlnk_dlnT+x*(a.dlnk_dlnT-b.dlnk_dlnT)/h,slope,
      a.dlnk_dX+x*(a.dlnk_dX-b.dlnk_dX)/h,a.dlnk_dZ+x*(a.dlnk_dZ-b.dlnk_dZ)/h,
      a.dlnk_dY3+x*(a.dlnk_dY3-b.dlnk_dY3)/h};
    const auto [w,dw]=ramp(x/width);
    if(w<1.) {
      const auto old=hot(T,rho,c);
      const double contrast=std::log(out.kappa/old.kappa);
      out.kappa=std::exp(std::log(old.kappa)+w*contrast);
      out.dlnk_dlnT=(1-w)*old.dlnk_dlnT+w*out.dlnk_dlnT;
      out.dlnk_dlnRho=(1-w)*old.dlnk_dlnRho+w*out.dlnk_dlnRho+dw/width*contrast;
      out.dlnk_dX=(1-w)*old.dlnk_dX+w*out.dlnk_dX;
      out.dlnk_dZ=(1-w)*old.dlnk_dZ+w*out.dlnk_dZ;
      out.dlnk_dY3=(1-w)*old.dlnk_dY3+w*out.dlnk_dY3;
    }
    if(!(out.kappa>0 && std::isfinite(out.kappa+out.dlnk_dlnT+out.dlnk_dlnRho)))
      throw std::domain_error("ConductiveInteriorOpacity: invalid hot dense continuation");
    return out;
  }
  const Opacity& source_;const Conduction& conduction_;double limit_,scale_;Domain domain_;
  mutable std::atomic<std::size_t> calls_{};
  mutable std::atomic<double> maximum_{};
  static std::pair<double,double> ramp(double u) {
    if(u<=0)return {0,0};if(u>=1)return {1,0};
    const double v=1-u;
    const double value=u<=.5?u*u*u*(10+u*(-15+6*u))
        :1-v*v*v*(10+v*(-15+6*v));
    return {value,30*u*u*v*v};
  }
};
} // namespace ember

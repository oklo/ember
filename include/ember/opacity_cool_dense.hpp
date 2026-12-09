#pragma once
#include "ember/opacity.hpp"
#include "ember/constants.hpp"
#include <atomic>
#include <algorithm>
#include <cmath>
#include <limits>

namespace ember {
// Optional dense continuation of a cool opacity source. The density slope
// tends to zero over 0.1 dex beyond the source edge; a sensitivity multiplier
// enters over the same interval. This is not a physical lower bound. Assess
// it where convection makes the structure insensitive to radiative opacity.
// Counters include trial evaluations as well as accepted models.
struct CoolDenseRecord { std::atomic<double> min_kP_over_T4{std::numeric_limits<double>::infinity()}, max_logR{-1e300}; std::atomic<long> evaluations{0}; };
class CoolDenseOpacity final : public Opacity {
public:
  CoolDenseOpacity(const Opacity& o,double edge,double max_logR,double scale):o_(o),edge_(edge),max_(max_logR),scale_(scale) {
    if(!(max_logR>edge+.1 && max_logR<=8 && scale>=.01 && scale<=100))throw std::invalid_argument("CoolDenseOpacity: invalid bound");
  }
  OpacityState eval(double T,double rho,const Composition& c) const override {
    if(!(std::isfinite(T) && std::isfinite(rho) && T>0 && rho>0))throw std::domain_error("CoolDenseOpacity: invalid state");
    const double lt=std::log10(T),logR=std::log10(rho)-3*(lt-6);
    if(T>=std::pow(10.,4.4) || logR<=edge_)return o_.eval(T,rho,c);
    if(logR>max_)throw std::domain_error("CoolDenseOpacity: beyond declared assessed continuation");
    auto e=o_.eval(T,std::pow(10.,edge_+3*(lt-6))*(1-1e-12),c);
    const double ln10=std::log(10.),h=.1,L=std::min(logR-edge_,h),u=L/h;
    // slope s(L)=s_e (1-u) in dln kappa/dlog R units -> ln kappa increase = s_e ln10 (L - L^2/(2h)); constant beyond h
    const double se=e.dlnk_dlnRho,grow=se*ln10*(L-L*L/(2*h));
    const double w=logR-edge_>=h?1.:u*u*u*(10+u*(-15+6*u)),dw=logR-edge_>=h?0.:30*u*u*(u-1)*(u-1)/h;
    const double lnscale=std::log(scale_);
    OpacityState r=e;r.kappa=e.kappa*std::exp(grow+w*lnscale);
    const double dgrow_dlogR=logR-edge_>=h?0.:se*ln10*(1-u);   // per log R
    r.dlnk_dlnRho=(dgrow_dlogR+dw*lnscale)/ln10;
    r.dlnk_dlnT=e.dlnk_dlnT+3*e.dlnk_dlnRho-3*r.dlnk_dlnRho;     // edge density moves as T^3; log R moves as -3 log T
    // The edge slope se also varies along the moving edge; the table has no second derivatives, so take
    // dse/dlnT by a centred difference along the edge (only beyond log R 6, where the continuation applies).
    {
      constexpr double d=1e-4;
      const auto edge_state=[&](double t){return o_.eval(t,std::pow(10.,edge_+3*(std::log10(t)-6))*(1-1e-12),c).dlnk_dlnRho;};
      const double dse=(edge_state(T*std::exp(d))-edge_state(T*std::exp(-d)))/(2*d);
      r.dlnk_dlnT+=dse*ln10*(L-L*L/(2*h));
    }
    // Differentiate the source's composition slopes inward from its density
    // edge, keeping the stencil within coverage. These mixed derivatives
    // supply the composition dependence of the tapered density slope.
    if(std::isfinite(e.dlnk_dX) || std::isfinite(e.dlnk_dZ) || std::isfinite(e.dlnk_dY3)) {
      constexpr double d=1e-4;
      const double edge_rho=std::pow(10.,edge_+3*(lt-6))*(1-1e-12);
      const auto b=o_.eval(T,edge_rho*std::exp(-d),c),a=o_.eval(T,edge_rho*std::exp(-2*d),c);
      const double factor=ln10*(L-L*L/(2*h))/(2*d);
      r.dlnk_dX+=factor*(3*e.dlnk_dX-4*b.dlnk_dX+a.dlnk_dX);
      r.dlnk_dZ+=factor*(3*e.dlnk_dZ-4*b.dlnk_dZ+a.dlnk_dZ);
      r.dlnk_dY3+=factor*(3*e.dlnk_dY3-4*b.dlnk_dY3+a.dlnk_dY3);
    }
    auto& rec=record_;
    const double P=rho*constants::kB*T/(2.33*constants::amu),q=r.kappa*P/std::pow(T,4);
    for(double old=rec.min_kP_over_T4.load();q<old && !rec.min_kP_over_T4.compare_exchange_weak(old,q););
    for(double old=rec.max_logR.load();logR>old && !rec.max_logR.compare_exchange_weak(old,logR););
    ++rec.evaluations;
    return r;
  }
  std::optional<DensityRange> density_range(double T,const Composition& c) const override {
    if(!(std::isfinite(T) && T>0))throw std::domain_error("CoolDenseOpacity: invalid temperature");
    auto r=o_.density_range(T,c);if(!r || T>=std::pow(10.,4.4))return r;
    r->max=std::max(r->max,std::pow(10.,max_+3*(std::log10(T)-6)));return r;
  }
  const char* name() const override {return "cool dense opacity approximation";}
  const CoolDenseRecord& record()const {return record_;}
private:
  mutable CoolDenseRecord record_;
  const Opacity& o_;double edge_,max_,scale_;
};
} // namespace ember

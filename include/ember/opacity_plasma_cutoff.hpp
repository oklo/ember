#pragma once
#include "ember/constants.hpp"
#include "ember/opacity.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace ember {

// Grey Rosseland weight above x: f(x) = 15/(4 pi^4) int_x^inf u^4 e^u/(e^u-1)^2 du, f(0)=1.
// Returns ln f and dln f/dln x. Uses e^u/(e^u-1)^2 = sum_n n e^{-n u}; for x >= 30 the
// n >= 2 terms are below e^-30 relative and the closed n=1 form is used.
inline double log_rosseland_tail(double x,double& dlnf_dlnx) {
  if(!(x>=0) || !std::isfinite(x))throw std::domain_error("plasma cutoff: invalid frequency ratio");
  if(x<1e-3){dlnf_dlnx=0;return 0;}
  constexpr double p=std::numbers::pi;
  const double log_norm=std::log(15/(4*p*p*p*p));
  const auto poly=[x](double n) {return x*x*x*x/n+4*x*x*x/(n*n)+12*x*x/(n*n*n)+24*x/(n*n*n*n)+24/(n*n*n*n*n);};
  if(x>=30) {
    const double q=poly(1);
    dlnf_dlnx=-x*x*x*x*x/q;
    return log_norm-x+std::log(q);
  }
  long double sum=0;
  for(int n=1;n<=4000;++n) {
    const long double term=n*std::exp(-static_cast<long double>(n)*x)*poly(n);
    sum+=term;
    if(term<1e-30L*sum)break;
  }
  const double e=std::expm1(x);
  dlnf_dlnx=-x*(x*x*x*x*std::exp(x)/(e*e))/static_cast<double>(sum);
  return log_norm+std::log(static_cast<double>(sum));
}

// Radiative opacity with the electron plasma-frequency cutoff. Photons below the
// plasma frequency do not propagate, so the radiative conductivity is reduced by
// the grey Rosseland weight f(x), x = hbar omega_p/kT (Shternin & Yakovlev 2009,
// PRD 79, 123004; unmagnetized, grey: not an exact spectral correction).
//
// The free-electron estimate counts only H and He electrons, each
// admitted by a pressure-ionization weight from the ionization-independent
// Wigner-Seitz radius a = (3/(4 pi n_ion))^(1/3) relative to the most bound
// hydrogenic orbit (a0 for H, a0/2 for He+). The weight is zero for
// a/r >= 0.62 and one for a/r <= 0.51 (pure H: 11 -> 20 g/cm^3; pure He4:
// 350 -> 630 g/cm^3). Metal electrons are never counted. Neutral, thermally
// ionized or partly ionized gas below these densities returns the inner
// opacity unchanged. These radius thresholds approximate pressure ionization;
// they are not an independently established lower bound on the electron density.
//
// For x <= 40 the inner opacity is returned unchanged (f is ignored, which
// overstates radiation). For x >= 50 radiation is kappa_base/f(x) and the inner
// chain is not called; kappa_base is a chosen small scenario value, not a
// proved lower bound on the uncut opacity. With the default 1e-6 cm^2/g the
// result exceeds 2e10 cm^2/g there. On the assessed cold-star profiles this
// makes radiation negligible compared with conduction. Between, ln kappa is a C2 blend in
// ln x and the inner chain must be supported. ln kappa is capped at 600 (finite
// opacity: radiation is negligible, not zero).
class PlasmaCutoffOpacity final : public Opacity {
public:
  static constexpr double x_none=40,x_full=50,radius_none=.62,radius_full=.51,maximum_log_kappa=600;
  static constexpr double bohr_radius=5.29177210903e-9,electron_charge=4.80320471257e-10,
      hbar=constants::h/(2*std::numbers::pi);

  explicit PlasmaCutoffOpacity(const Opacity& inner,double kappa_base=1e-6)
      : inner_(inner),base_(kappa_base) {
    if(inner.includes_conduction() || !(kappa_base>=1e-10 && kappa_base<=1e-2))
      throw std::invalid_argument("PlasmaCutoffOpacity: invalid inner opacity or base");
  }

  // Moles of admitted electrons per gram; logarithmic derivatives of their
  // volume density in rho, and of their count per gram in X, Z and Y3.
  struct FreeElectrons {
    double per_gram{},dln_dlnrho{};
    std::array<double,3> composition_slopes{};
  };
  static FreeElectrons free_electrons(double rho,const Composition& c) {
    double hydrogen=0,helium=0;
    for(std::size_t i=0;i<NSPEC;++i)if(!is_metal_species(i))
      (nuclides[i].Z==1?hydrogen:helium)+=nuclides[i].Z*c.X[i]/c.abundance_weight(i);
    // Metals add ions (a smaller Wigner-Seitz radius) but no counted electrons.
    const double ions=c.mu_ions_inv();
    if(!(rho>0 && ions>0 && std::isfinite(rho*ions)))
      throw std::domain_error("PlasmaCutoffOpacity: invalid density or composition");
    const double radius=std::cbrt(3/(4*std::numbers::pi*rho*constants::NA*ions));
    const double width=std::log(radius_none/radius_full);
    FreeElectrons out;double derivative=0;
    std::array<double,2> weights{};unsigned species=0;
    for(const auto& [electrons,orbit]:{std::pair{hydrogen,bohr_radius},std::pair{helium,bohr_radius/2}}) {
      const auto [w,dw]=ramp(std::log(radius_none*orbit/radius)/width);
      weights[species++]=w;
      out.per_gram+=w*electrons;derivative+=dw/(3*width)*electrons;   // radius ~ rho^(-1/3)
    }
    if(out.per_gram>0) {
      out.dln_dlnrho=1+derivative/out.per_gram;
      double metal_ions=0;
      if(c.metal_inventory==MetalInventory::gs98)metal_ions=c.metal_ion_moment(0);
      else if(c.Z()>0) {
        for(std::size_t i=METAL_BEGIN;i<METAL_END;++i)
          metal_ions+=c.X[i]/c.Z()/c.abundance_weight(i);
      } else metal_ions=1/c.abundance_weight(METAL_END-1);
      const double h=1/c.abundance_weight(0),he3=1/c.abundance_weight(1),he4=1/c.abundance_weight(2);
      const std::array<double,3> ion_slopes{h-he4,metal_ions-he4,he3-he4};
      const std::array<double,3> direct{weights[0]*h-2*weights[1]*he4,
          -2*weights[1]*he4,2*weights[1]*(he3-he4)};
      for(unsigned k=0;k<3;++k)
        out.composition_slopes[k]=(direct[k]+derivative*ion_slopes[k]/ions)/out.per_gram;
    }
    return out;
  }

  // ln x and the response of ln x to ln(free electrons per volume).
  static double log_frequency_ratio(double T,double rho,double electrons_per_gram,double& dlnx_dlnne) {
    const double ne=rho*constants::NA*electrons_per_gram;
    const double xr=hbar*std::cbrt(3*std::numbers::pi*std::numbers::pi*ne)/(constants::me*constants::c);
    const double gamma2=1+xr*xr;
    dlnx_dlnne=.5-xr*xr/(6*gamma2);
    return std::log(hbar/(constants::kB*T))+.5*std::log(4*std::numbers::pi*ne*electron_charge*electron_charge
        /(constants::me*std::sqrt(gamma2)));
  }

  OpacityState eval(double T,double rho,const Composition& c) const override {
    if(!(T>0 && std::isfinite(T)))throw std::domain_error("PlasmaCutoffOpacity: invalid temperature");
    const auto free=free_electrons(rho,c);
    if(!(free.per_gram>0))return inner_.eval(T,rho,c);
    double dlnx_dlnne;
    const double lnx=log_frequency_ratio(T,rho,free.per_gram,dlnx_dlnne),x=std::exp(lnx);
    if(x<=x_none)return inner_.eval(T,rho,c);
    // Composition enters through the admitted electrons and the ion density, at fixed rho.
    const double dlnx_dX=dlnx_dlnne*free.composition_slopes[0],
        dlnx_dZ=dlnx_dlnne*free.composition_slopes[1],dlnx_dY3=dlnx_dlnne*free.composition_slopes[2];
    const double dlnx_dlnrho=dlnx_dlnne*free.dln_dlnrho;
    double s;
    double lnk=std::log(base_)-log_rosseland_tail(x,s);
    if(lnk>maximum_log_kappa){lnk=maximum_log_kappa;s=0;}
    OpacityState cut{std::exp(lnk),s,-s*dlnx_dlnrho,-s*dlnx_dX,-s*dlnx_dZ,-s*dlnx_dY3};
    if(x>=x_full){full_.fetch_add(1,std::memory_order_relaxed);return cut;}
    const auto in=inner_.eval(T,rho,c);
    if(!(in.kappa>0 && std::isfinite(in.kappa)))throw std::domain_error("PlasmaCutoffOpacity: invalid inner opacity");
    const double width=std::log(x_full/x_none);
    const auto [w,dwu]=ramp((lnx-std::log(x_none))/width);
    const double dw=dwu/width,contrast=lnk-std::log(in.kappa);   // dw/dln x
    const auto mix=[&](double inner,double outer,double dlnx) {
      return (std::isfinite(inner)?(1-w)*inner:0.)+w*outer+dw*dlnx*contrast;
    };
    OpacityState out{std::exp(std::log(in.kappa)+w*contrast),mix(in.dlnk_dlnT,cut.dlnk_dlnT,-1),
        mix(in.dlnk_dlnRho,cut.dlnk_dlnRho,dlnx_dlnrho),mix(in.dlnk_dX,cut.dlnk_dX,dlnx_dX),
        mix(in.dlnk_dZ,cut.dlnk_dZ,dlnx_dZ),mix(in.dlnk_dY3,cut.dlnk_dY3,dlnx_dY3)};
    blend_.fetch_add(1,std::memory_order_relaxed);
    return out;
  }
  std::optional<DensityRange> density_range(double T,const Composition& c) const override {
    return inner_.density_range(T,c);
  }
  const char* name() const override {return "plasma-frequency cutoff of radiative opacity in pressure-ionized H/He";}
  std::size_t blended_evaluations() const {return blend_.load(std::memory_order_relaxed);}
  std::size_t cutoff_evaluations() const {return full_.load(std::memory_order_relaxed);}

  static std::pair<double,double> ramp(double u) {
    if(u<=0)return {0.,0.};
    if(u>=1)return {1.,0.};
    return {u*u*u*(10+u*(-15+6*u)),30*u*u*(1-u)*(1-u)};
  }

private:
  const Opacity& inner_;
  double base_;
  mutable std::atomic<std::size_t> blend_{0},full_{0};
};

} // namespace ember

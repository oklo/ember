#pragma once
#include "ember/conduction.hpp"
#include <atomic>
#include <algorithm>
#include <cmath>
#include <limits>

namespace ember {
// Optional continuation of an ionized source below 1000 K. Its Spitzer
// scaling is a sensitivity approximation in neutral planetary envelopes,
// not a neutral-gas conductivity model. Use only after assessing its flux.
class CoolSpitzerConduction final : public Conduction {
public:
  explicit CoolSpitzerConduction(std::shared_ptr<Conduction> source):source_(std::move(source)) {
    if(!source_)throw std::invalid_argument("CoolSpitzerConduction: missing source");
  }
  OpacityState eval(double T,double rho,const Composition& c) const override {
    if(!(std::isfinite(T) && T>0))throw std::domain_error("CoolSpitzerConduction: invalid temperature");
    if(T>=floor_)return source_->eval(T,rho,c);
    auto s=source_->eval(floor_,rho,c);
    s.kappa*=std::sqrt(T/floor_);s.dlnk_dlnT=.5;
    ++evaluations_;
    for(double old=minimum_.load();s.kappa<old && !minimum_.compare_exchange_weak(old,s.kappa);){}
    return s;
  }
  std::optional<Opacity::DensityRange> density_range(double T,const Composition& c) const override {
    if(!(std::isfinite(T) && T>0))throw std::domain_error("CoolSpitzerConduction: invalid temperature");
    return source_->density_range(std::max(T,floor_),c);
  }
  const char* name() const override {return "ionized source with cool Spitzer approximation";}
  long long evaluations()const {return evaluations_.load();}
  double minimum_opacity()const {return minimum_.load();}
private:
  std::shared_ptr<Conduction> source_;
  mutable std::atomic<long long> evaluations_{};
  mutable std::atomic<double> minimum_{std::numeric_limits<double>::infinity()};
  static constexpr double floor_=1000.;
};
} // namespace ember

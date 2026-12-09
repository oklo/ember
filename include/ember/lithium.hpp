#pragma once
// Trace Li-7 depletion diagnostic. It has no feedback on structure,
// composition, energy or time steps.
//
// Reaction: 7Li(p,alpha)4He (PPReaction::lithium7_p), through the same
// Gamow-peak quadrature and electron screening as the pp reactions, with the
// bare S(E) = 53 + 213 E - 336 E^2 keV b (E in MeV; S(0) = 53 +/- 5 keV b) of
// Lamia et al. (2012, A&A 541, A158, eq. 5), fitted over 0.01-0.4 MeV and set
// to zero above 0.4 MeV. Solar Fusion II recommended S(0) = 55 +/- 6 keV b.
//
// Scope: one whole-star reservoir, valid only while the star is FULLY
// CONVECTIVE (a single mixing region spanning every cell). The destruction
// rate is the mass average over all cells of rho N_A<sigma v> X_H/A_H, with
// baryonic A_H = Composition::abundance_weight(0) and each cell's resolved T
// and rho. The first accepted state that is not fully convective permanently
// invalidates the diagnostic (valid = false, invalid_age set, ratio frozen).
// Material entering or leaving a partial mixing region is not tracked.
//
// Integration over an accepted step uses the logarithmic mean of the
// end-point rates, which is exact for a rate changing exponentially in time.
// While Li/Li0 >= 1e-3, max_step_depletion and max_rate_change record the
// largest per-step |Delta ln(Li)| and |ln(lambda_new/lambda_old)| as
// indicators. Below 1e5 K the rate is zero, as for the pp reactions.
//
// History origin: 'complete' is true only when the integration started at the
// seed model (origin_age 0). A restart without a sidecar starts a new partial
// history at origin_age (which may itself be 0); both are written to every
// sidecar and carried through all further restarts.
#include "ember/evolution.hpp"
#include "ember/nuclear.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace ember {

struct LithiumDiagnostic {
  double log_ratio{0};           // ln(N_Li/N_Li,0) of the whole-star reservoir
  double rate{0};                // mass-averaged destruction rate at the last accepted state, s^-1
  double max_step_depletion{0};  // largest per-step depletion (ln units) while Li/Li0 >= 1e-3
  double max_rate_change{0};     // largest per-step |ln(lambda_new/lambda_old)| while Li/Li0 >= 1e-3
  std::size_t omitted_cells{0};  // cells where the screening model omitted the reaction
  bool valid{true};              // false once the star is not fully convective
  double invalid_age{-1};        // age (s) of the first non-fully-convective accepted state
  bool complete{true};           // integration began at the seed model
  double origin_age{0};          // age (s) at which this history began
};

inline bool fully_convective(const Model& m,const Physics& physics) {
  const auto regions=convective_mixing_regions(m,physics);
  return regions.size()==1 && regions.front().first==0 && regions.front().second==m.size();
}

// Whole-star mass-averaged 7Li destruction rate (s^-1). Callers check scope first.
inline double lithium_rate(const Model& m,PPScreening screening,std::size_t* omitted=nullptr) {
  const auto w=nodal_mass_weights(m);
  long double num=0,den=0;
  for(std::size_t i=0;i<m.size();++i) {
    den+=w[i];
    const double T=m.T(i);
    if(T<1e5)continue;
    if(T>6e7)throw std::domain_error("lithium diagnostic: Solar Fusion quadrature limited to T<=6e7 K");
    const auto s=pp_screening(T,m.rho(i),m.comp[i],PPReaction::lithium7_p,screening);
    if(s.reaction_omitted) {if(omitted)++*omitted;continue;}
    const auto r=pp_rate_response(T,m.rho(i),m.comp[i],PPReaction::lithium7_p,PPRates::solar_fusion_iii,screening);
    num+=static_cast<long double>(w[i])*m.rho(i)*r.molar_rate*m.comp[i].X[0]/m.comp[i].abundance_weight(0);
  }
  return den>0?static_cast<double>(num/den):0;
}

// State transition over one accepted step ending at 'age' (separated from the
// model so the scope rule is testable without a stellar model).
inline void advance_lithium_state(LithiumDiagnostic& s,bool fully_convective_now,double rate_new,
                                  double age,double dt_seconds) {
  if(!s.valid)return;
  if(!fully_convective_now) {s.valid=false;s.invalid_age=age;return;}
  if(!std::isfinite(rate_new) || rate_new<0)throw std::domain_error("lithium diagnostic: invalid rate");
  if(!std::isfinite(dt_seconds) || dt_seconds<0)throw std::domain_error("lithium diagnostic: invalid step");
  const double change=s.rate>0 && rate_new>0?std::log(rate_new/s.rate):0;
  const double mean=std::abs(change)>1e-8?(rate_new-s.rate)/change:.5*(s.rate+rate_new);
  const double d=mean*dt_seconds;
  if(s.log_ratio>=std::log(1e-3)) {
    s.max_step_depletion=std::max(s.max_step_depletion,d);
    s.max_rate_change=std::max(s.max_rate_change,std::abs(change));
  }
  s.log_ratio-=d;s.rate=rate_new;
}

inline void advance_lithium(LithiumDiagnostic& s,const Model& m,const Physics& physics,PPScreening screening,double dt_seconds) {
  if(!s.valid)return;
  const bool full=fully_convective(m,physics);
  const double rate=full?lithium_rate(m,screening,&s.omitted_cells):0;
  advance_lithium_state(s,full,rate,m.age,dt_seconds);
}

// Sidecar beside a checkpoint; the checkpoint format and identity are unchanged.
inline void write_lithium_sidecar(const std::string& path,double age,const LithiumDiagnostic& s) {
  std::ofstream out(path+".lithium");out.precision(17);
  out<<"EMBER_LITHIUM_DIAGNOSTIC 3\n"<<age<<' '<<s.log_ratio<<' '<<s.rate<<' '<<s.max_step_depletion<<' '
     <<s.max_rate_change<<' '<<s.omitted_cells<<' '<<s.valid<<' '<<s.invalid_age<<' '<<s.complete<<' '<<s.origin_age<<'\n';
  if(!out)throw std::runtime_error("lithium sidecar: write failed for "+path+".lithium");
}
// Returns false only when no sidecar file exists (absent history). A file that
// exists but cannot be opened, has an unknown header, a malformed, truncated or
// out-of-range record, trailing data or a different age throws.
inline bool read_lithium_sidecar(const std::string& path,double age,LithiumDiagnostic& s) {
  const std::string file=path+".lithium";
  std::error_code ec;
  if(!std::filesystem::exists(file,ec)) {
    if(ec)throw std::runtime_error("lithium sidecar: cannot determine whether "+file+" exists");
    return false;
  }
  std::ifstream in(file);
  if(!in)throw std::runtime_error("lithium sidecar: present but unreadable: "+file);
  std::string magic;int version{};double a{};LithiumDiagnostic r;
  if(!(in>>magic>>version) || magic!="EMBER_LITHIUM_DIAGNOSTIC" || version!=3)
    throw std::runtime_error("lithium sidecar: unrecognized header in "+file);
  if(!(in>>a>>r.log_ratio>>r.rate>>r.max_step_depletion>>r.max_rate_change>>r.omitted_cells>>r.valid
       >>r.invalid_age>>r.complete>>r.origin_age))
    throw std::runtime_error("lithium sidecar: malformed record in "+file);
  std::string extra;if(in>>extra)throw std::runtime_error("lithium sidecar: trailing data in "+file);
  const bool ok=std::isfinite(a) && std::isfinite(r.log_ratio) && r.log_ratio<=0 && std::isfinite(r.rate) && r.rate>=0
      && std::isfinite(r.max_step_depletion) && r.max_step_depletion>=0 && std::isfinite(r.max_rate_change)
      && r.max_rate_change>=0 && std::isfinite(r.origin_age) && r.origin_age>=0 && r.origin_age<=a
      && std::isfinite(r.invalid_age) && (r.valid?r.invalid_age==-1:(r.invalid_age>=0 && r.invalid_age<=a))
      && (!r.complete || r.origin_age==0);   // a complete history begins at the seed; a partial one may begin at 0
  if(!ok)throw std::runtime_error("lithium sidecar: out-of-range values in "+file);
  if(a!=age)throw std::runtime_error("lithium sidecar: age differs from restart checkpoint");
  s=r;return true;
}

} // namespace ember

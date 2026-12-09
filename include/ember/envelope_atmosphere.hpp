#pragma once
#include <stdexcept>
// Hydrostatic outer layer between an atmosphere matching point and enclosed mass M-dM.
// The boundary arguments refer to the mesh radius r_b: Teff_b^4=L/(4 pi sigma r_b^2)
// and g_b=G M/r_b^2. photosphere() supplies the physical surface radius and Teff.
//
// Composition and luminosity are constant through the layer; mixing-length
// transport uses the supplied opacity. Thermodynamics can use the interior EOS
// or an explicit source table. The layer's mass, composition and thermal energy
// enter the evolution through the outer cell's reservoir; its internal energy
// distribution is approximated by the base state. Mass above optical-depth matches
// is neglected; a pressure match includes its plane-parallel overlying mass.
#include "ember/atmosphere.hpp"
#include "ember/opacity.hpp"
#include <array>
#include <atomic>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

namespace ember {

// Optional cold molecular-hydrogen cover in the native envelope gradient (surface assessment branch).
extern bool envelope_cold_h2_layer;
extern double cold_h2_solid_conductivity,cold_h2_opacity_scale;
extern bool envelope_cold_h2_density,envelope_cold_h2_slack;
extern double cold_h2_fluid_conductivity_scale,cold_h2_grad_ad;
extern bool cold_h2_grad_ad_pressure,cold_h2_fluid_bridgman;
enum class EnvelopeMetals { reject, neutral, ionized };
enum class EnvelopeIntegration { backward_euler, sdirk2, rk4, automatic };
// automatic: each integration first uses checked RK4; on a stiffness signal (minimum step, non-finite error, or more
// than the RK4 step cap) that integration alone is repeated with L-stable SDIRK2. Material refusals still propagate.
struct StiffEnvelopeIntegration : std::domain_error {using std::domain_error::domain_error;};

// Envelope integration is naturally expressed at fixed temperature and pressure.
// Providers also supply the density used at the top atmosphere boundary.
class EnvelopeThermodynamics : public PressureDensity {
public:
  struct State { double rho, cp, delta, grad_ad, chiRho; };
  virtual State at_pressure(double lnT, double lnP, const Composition&, double& guess) const = 0;
};

class EnvelopeSource {
public:
  explicit EnvelopeSource(const std::string& path);
  struct State { double lnP, grad_ad, cp, delta, chiRho; };
  // Bicubic (Catmull-Rom) in (ln T, ln rho) per composition plane, bilinear between planes in (X, Y3).
  State eval(double lnT, double lnrho, double X, double Y3) const;
  double lnrho_from(double lnT, double lnP, double X, double Y3, double guess) const;
  using PressureState = EnvelopeThermodynamics::State;
  PressureState at_pressure(double lnT,double lnP,const Composition&,double& guess,EnvelopeMetals) const;
  std::array<double,2> X_interval() const { return {X_.front(), X_.back()}; }
  std::array<double,2> Y3_interval() const { return {Y3_.front(), Y3_.back()}; }
  std::array<double,2> lnrho_interval() const { return {lr_[1], lr_[lr_.size()-2]}; }
private:
  std::vector<double> X_, Y3_, lt_, lr_;
  std::vector<std::array<std::vector<double>,5>> planes_;   // [plane][quantity][iT*nr + ir]
};

// Density at the top of an integrated source envelope must use that source,
// not an interior EOS whose supported temperature range may be much hotter.
class EnvelopeSourceDensity final : public EnvelopeThermodynamics {
public:
  EnvelopeSourceDensity(const EnvelopeSource& source, EnvelopeMetals metals)
      : source_(source), metals_(metals) {}
  double rho_from_PT(double T, double P, const Composition&,
                     double rho_guess = 0.0) const override;
  State at_pressure(double lnT, double lnP, const Composition& c, double& guess) const override {
    return source_.at_pressure(lnT,lnP,c,guess,metals_);
  }
private:
  const EnvelopeSource& source_;
  EnvelopeMetals metals_;
};

struct EnvelopeSurface {
  double R{}, Teff{}, L{}, T100{}, P100{};        // true photospheric radius/temperature and luminosity
  double T_base{}, P_base{}, rho_base{}, r_base{};
  std::size_t steps{};
};

class EnvelopeAtmosphere final : public Atmosphere {
public:
  EnvelopeAtmosphere(const Atmosphere& top, const Opacity& opacity, const EnvelopeSource& source,
                     double alpha_mlt, double total_mass, double envelope_mass, double steps_per_unit_lnP = 40,
                     EnvelopeMetals metals = EnvelopeMetals::reject);
  EnvelopeAtmosphere(const Atmosphere& top, const Opacity& opacity, const Eos& eos,
                     double alpha_mlt, double total_mass, double envelope_mass, double steps_per_unit_lnP = 40);
  EnvelopeAtmosphere(const Atmosphere& top, const Opacity& opacity, const EnvelopeThermodynamics&,
                     double alpha_mlt, double total_mass, double envelope_mass, double steps_per_unit_lnP = 40);
  AtmosphereState eval(double Teff_b, double g_b, const Composition&) const override;
  AtmosphereState eval_value(double Teff_b, double g_b, const Composition&) const override;
  void evaluation_threads(std::size_t threads);
  // Cache only identical boundary and composition queries. Configure before use.
  void exact_value_reuse(bool enabled);
  std::size_t values_reused() const { return values_reused_; }
  // Modified Newton: reuse nearby boundary derivatives, never boundary values.
  // Refresh after at most seven uses or a composition/structure displacement.
  void jacobian_reuse(double radius);
  // Positive tolerance selects checked integration with the chosen method.
  // Zero retains the fixed-step RK4 method.
  void integration_tolerance(double tolerance);
  void integration_method(EnvelopeIntegration method);
  std::size_t jacobian_reused() const { return jacobian_reused_; }
  std::size_t jacobian_computed() const { return jacobian_computed_; }
  const char* name() const override { return "integrated outer envelope"; }
  // True surface for diagnostics (same solve as eval, no derivatives).
  EnvelopeSurface photosphere(double Teff_b, double g_b, const Composition&) const;
  // Initialize from physical surface quantities; the structure mesh ends at r_base.
  EnvelopeSurface from_photosphere(double Teff, double R, const Composition& c) const {
    auto result=integrate(Teff,R,c);
    ratio_.store(R/result.r_base);
    return result;
  }
  double envelope_mass() const { return dM_; }
  // Applies to the H/He source-table constructor, not the interior-EOS constructor.
  static constexpr double max_Z = 1e-6;
  // AtmosphereState::tau for this boundary: the match is at a mass depth, not an optical depth. This atmosphere is
  // the outermost selection and must not be wrapped by composition/gravity interval blends.
  static constexpr double tau_sentinel = -1;
private:
  EnvelopeSurface integrate(double Teff, double R, const Composition&) const;   // from the atmosphere match down to M - dM
  EnvelopeSurface integrate_with(double Teff, double R, const Composition&, EnvelopeIntegration method,
      std::size_t max_steps, bool stiffness_signal) const;
 public:
  std::size_t automatic_fallbacks() const {return automatic_fallbacks_.load();}
  std::size_t automatic_rk4() const {return automatic_rk4_.load();}
 private:
  mutable std::atomic<std::size_t> automatic_fallbacks_{0},automatic_rk4_{0};
  EnvelopeSurface solve(double L, double r_b, const Composition&) const;         // root in R
  EnvelopeSource::PressureState at_pressure(double lnT,double lnP,const Composition&,double& guess) const;
  const Atmosphere& top_; const Opacity& opacity_;
  std::optional<EnvelopeSourceDensity> table_source_;
  const EnvelopeThermodynamics* thermodynamics_{};
  const Eos* eos_{};
  double alpha_, M_, dM_, per_unit_;
  double integration_tolerance_{};
  EnvelopeIntegration integration_method_{EnvelopeIntegration::backward_euler};
  std::size_t threads_{1};
  double jacobian_radius_{};
  struct JacobianCache {
    bool valid{};
    double logTeff{}, logg{};
    Composition composition{};
    std::array<double,4> derivatives{};
    unsigned uses{};
  };
  mutable JacobianCache jacobian_;
  mutable std::mutex jacobian_mutex_;
  mutable std::atomic<std::size_t> jacobian_reused_{0}, jacobian_computed_{0};
  mutable std::atomic<double> ratio_{0};   // last R/r_b, used as a radius-root starting guess
  mutable std::atomic<std::size_t> integrations_{0};
  struct ValueEntry {double Teff,gravity;Composition composition;EnvelopeSurface result;};
  bool value_reuse_{};
  mutable std::mutex value_mutex_;
  mutable std::vector<ValueEntry> values_;
  mutable std::atomic<std::size_t> values_reused_{0};
public:
  std::size_t integrations() const { return integrations_; }
};

} // namespace ember

namespace ember {

// Tabulated EnvelopeAtmosphere. Nodes on a uniform (ln Teff_b, ln g_b) grid for each explicit (X, Y3) plane of
// the layer source; each node stores ln T_b, ln P_b, ln R (true photosphere) and their first derivatives from the
// native reference. Bicubic Hermite in (ln Teff_b, ln g_b) (cross derivatives by centred differences of the stored
// slopes), bilinear in (X, Y3). Outside the grid or the composition interval it throws.
class EnvelopeMapAtmosphere final : public Atmosphere {
public:
  explicit EnvelopeMapAtmosphere(const std::string& path);
  AtmosphereState eval(double Teff_b, double g_b, const Composition&) const override;
  const char* name() const override { return "tabulated outer envelope"; }
  // True photospheric radius and Teff for the same base state.
  std::array<double,2> photosphere_R_Teff(double Teff_b, double g_b, const Composition&) const;
  double envelope_mass() const { return dM_; }
  double total_mass() const { return M_; }
  struct Values { double lnT, lnP, lnR, dT[2], dP[2], dR[2]; };
  Values values(double Teff_b, double g_b, const Composition&) const;
private:
  double M_{}, dM_{};
  std::vector<double> X_, Y3_, lte_, lg_;
  // [plane][q][it*ng+ig], q: 0..2 value (lnT, lnP, lnR), 3..8 slopes (dT/dlte, dT/dlg, dP/dlte, dP/dlg, dR/dlte, dR/dlg)
  std::vector<std::array<std::vector<double>,9>> planes_;
  std::array<double,9> plane_hermite(std::size_t plane, double x, double y) const;
};

}  // namespace ember

// Limit tests for the equation of state.  Each one is a place where the answer
// is known independently of the code, so a regression shows up as a physics
// statement rather than a changed number.
#include "ember/eos.hpp"
#include "ember/eos_composite.hpp"
#include "ember/constants.hpp"
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <string>
#include <limits>

using namespace ember;
using namespace ember::constants;

static int failures = 0;
static void check(bool ok, const std::string& what, double got, double want, double tol) {
  const double rel = std::abs(got - want) / (std::abs(want) > 0 ? std::abs(want) : 1.0);
  if (!ok) ++failures;
  std::printf("  [%s] %-46s got %-13.6g want %-13.6g (rel %.2e, tol %.0e)\n",
              ok ? "PASS" : "FAIL", what.c_str(), got, want, rel, tol);
}
static void near(double got, double want, double tol, const std::string& what) {
  check(std::abs(got - want) <= tol * std::abs(want), what, got, want, tol);
}

int main() {
  IdealEos eos;
  const Composition h_pure = [] { Composition cc{}; cc[Species::H1] = 1.0; return cc; }();
  const Composition solar = solar_scaled(0.70, 0.014);

  std::printf("ember equation of state - limit tests (%s)\n\n", eos.name());

  // 1. Non-degenerate, gas-dominated: P -> (n_i + n_e) R rho T exactly.
  //    The point has to earn the name.  At T=1e6, rho=1e-4 radiation is 13%
  //    of the pressure and chi_T is legitimately 1.40, which looks like a bug
  //    and is not one; here P_rad/P_gas ~ 1e-4 and e^eta ~ 4e-4, so both
  //    corrections sit below the tolerance.
  {
    const double T = 1.0e5, rho = 1.0e-4;
    const auto s = eos.eval(T, rho, h_pure);
    const double Pid = (h_pure.mu_ions_inv() + h_pure.mu_elec_inv()) * R_gas * rho * T;
    near(s.P, Pid, 2e-3, "ideal limit: P = (ni+ne) R rho T");
    near(s.chiT, 1.0, 2e-3, "ideal limit: chi_T = 1");
    near(s.chiRho, 1.0, 2e-3, "ideal limit: chi_rho = 1");
    near(s.Gamma1, 5.0 / 3.0, 3e-3, "ideal limit: Gamma_1 = 5/3");
    near(s.grad_ad, 0.4, 3e-3, "ideal limit: grad_ad = 2/5");
  }

  // 2. Radiation-dominated: Gamma_1 -> 4/3, grad_ad -> 1/4.
  {
    const double T = 1.0e8, rho = 1.0e-6;
    const auto s = eos.eval(T, rho, h_pure);
    near(s.Gamma1, 4.0 / 3.0, 2e-2, "radiation limit: Gamma_1 -> 4/3");
    near(s.grad_ad, 0.25, 3e-2, "radiation limit: grad_ad -> 1/4");
  }

  // 3. Strong non-relativistic degeneracy: P_e -> K rho^{5/3}, so chi_rho -> 5/3
  //    and the pressure becomes nearly independent of temperature.
  {
    const double T = 1.0e6, rho = 1.0e4;
    const auto s = eos.eval(T, rho, h_pure);
    near(s.chiRho, 5.0 / 3.0, 3e-2, "degenerate limit: chi_rho -> 5/3");
    check(s.chiT < 0.1, "degenerate limit: chi_T << 1", s.chiT, 0.0, 0.1);
    // Absolute check against the zero-temperature Chandrasekhar constant.
    const double K = 1.0036e13; // dyn cm^-2 (g/cm^3)^{-5/3}, mu_e = 1
    const double mue = 1.0 / h_pure.mu_elec_inv();
    const double Pdeg = K * std::pow(rho / mue, 5.0 / 3.0);
    near(s.P, Pdeg, 5e-2, "degenerate limit: P = K (rho/mu_e)^5/3");
  }

  // 3b. Ultra-relativistic degeneracy: P -> K' (rho/mu_e)^{4/3}, chi_rho -> 4/3.
  //     This is the limit the non-relativistic treatment cannot reach at all,
  //     and the 0.1 Msun white dwarf core sits between it and the 5/3 law.
  {
    const double T = 1.0e6, rho = 1.0e8;
    const auto s = eos.eval(T, rho, h_pure);
    near(s.chiRho, 4.0 / 3.0, 3e-2, "ultra-relativistic: chi_rho -> 4/3");
    const double Kur = 1.2435e15; // dyn cm^-2 (g/cm^3)^{-4/3}, mu_e = 1
    const double mue = 1.0 / h_pure.mu_elec_inv();
    near(s.P, Kur * std::pow(rho / mue, 4.0 / 3.0), 5e-2,
         "ultra-relativistic: P = K' (rho/mu_e)^4/3");
  }

  // 3c. The regime that actually matters here: a 0.1 Msun helium white dwarf
  //     core, mildly relativistic and strongly degenerate, where neither
  //     limiting law is accurate and only the full integral will do.
  {
    const double T = 3.0e6, rho = 3.0e5;
    Composition he{}; he[Species::He4] = 1.0;
    const auto s = eos.eval(T, rho, he);
    const double xF = std::cbrt(rho / (1.0 / he.mu_elec_inv()) / 9.7393e5);
    check(xF > 0.4 && xF < 1.5, "WD core is mildly relativistic (p_F/mc)", xF, 0.7, 1.0);
    check(s.chiRho > 4.0 / 3.0 && s.chiRho < 5.0 / 3.0,
          "WD core: 4/3 < chi_rho < 5/3", s.chiRho, 1.5, 1.0);
  }

  // Strongly degenerate thermal response: cv = pi^2 ne kB^2 T/(rho pF vF).
  // This is tiny compared with the zero-temperature electron energy. Direct
  // subtraction loses up to 0.2 percent at these cold states in double precision.
  // Test electrons separately so a larger ionic heat capacity cannot hide it.
  {
    Composition he{};he[Species::He4]=1.;he.basis=AbundanceBasis::baryon_mass;
    ElectronGas electrons;
    for(double rho:{1e3,1e4,1e5,1e6}) for(double T:{100.,1000.,1e4}) {
      const double ne=he.mu_elec_inv()*NA*rho;
      const double pF=h*std::cbrt(3*ne/(8*M_PI)),xF=pF/(me*c_light);
      const double vF=c_light*xF/std::sqrt(1+xF*xF);
      const double cv=M_PI*M_PI*ne*kB*kB*T/(rho*pF*vF);
      const double thermal_gamma=(2+xF*xF)/(3*(1+xF*xF));
      const auto e=electrons.eval_with_derivatives(T,rho,he);
      near(e.dE_dlnT/T,cv,3e-6,"cold electrons: Sommerfeld heat capacity");
      near(e.S,cv,3e-6,"cold electrons: entropy tends to Sommerfeld cv");
      near(e.dP_dlnT,thermal_gamma*rho*T*cv,3e-6,"cold electrons: thermal pressure response");
      near(e.d2E_dlnT2,2*T*cv,5e-6,"cold electrons: heat-capacity temperature derivative");
      near(e.d2E_dlnTdlnRho,-thermal_gamma*T*cv,5e-6,"cold electrons: heat-capacity density derivative");
      const auto value=electrons.eval(T,rho,he);
      near(value.dE_dlnT,e.dE_dlnT,1e-14,"cold electrons: value/response agreement");
    }
  }

  // Entropy is an independently differentiated thermodynamic function.
  // Check the first law and Maxwell relation from classical through cold
  // degenerate electrons, including both sides of the entropy branch join.
  {
    ElectronGas electrons;IonGas ions;Radiation radiation;
    CompositeEos composite;
    Composition he{};he[Species::He4]=1.;he.basis=AbundanceBasis::baryon_mass;
    const double step=1e-4;
    for(const EosComponent* part:{static_cast<const EosComponent*>(&electrons),
                                static_cast<const EosComponent*>(&ions),
                                static_cast<const EosComponent*>(&radiation)}) {
      for(double T:{100.,1e4,1e6,1e8}) for(double rho:{1e-6,1.,1e3,1e6}) {
        const auto state=part->eval(T,rho,he);
        const double dsT=(part->eval(T*std::exp(step),rho,he).S-
                          part->eval(T*std::exp(-step),rho,he).S)/(2*step);
        const double dsR=(part->eval(T,rho*std::exp(step),he).S-
                          part->eval(T,rho*std::exp(-step),he).S)/(2*step);
        near(dsT,state.dE_dlnT/T,2e-6,std::string(part->name())+": dS/dlnT=cv");
        near(dsR,-state.dP_dlnT/(rho*T),2e-6,std::string(part->name())+": entropy Maxwell relation");
      }
    }
    for(double T:{1e5,1e6,1e7}) {
      auto mixture=solar;mixture.basis=AbundanceBasis::baryon_mass;
      mixture.metal_inventory=MetalInventory::gs98;
      const auto value=eos.eval(T,1e3,mixture);
      const auto assembled=composite.eval(T,1e3,mixture);
      near(value.S,assembled.S,1e-14,"entropy: independent total assembly agrees");
      const double dsT=(composite.eval(T*std::exp(step),1e3,mixture).S-
                        composite.eval(T*std::exp(-step),1e3,mixture).S)/(2*step);
      near(dsT,assembled.cv,2e-6,"GS98 entropy: expanded metal mixture first law");
    }
    // Mixing entropy cannot be obtained from just one average ionic mass.
    Composition hh=h_pure;hh.basis=AbundanceBasis::baryon_mass;
    Composition mix{};mix.basis=AbundanceBasis::baryon_mass;
    mix[Species::H1]=.2;mix[Species::He4]=.8;
    const double ideal_mixing=-R_gas*(.2*std::log(.2)+.8/4*std::log(.8));
    near(ions.eval(1e6,1.,mix).S-.2*ions.eval(1e6,1.,hh).S-
         .8*ions.eval(1e6,1.,he).S,ideal_mixing,1e-13,
         "ions: ideal mixing entropy includes species counts");
    // Maxwell-Boltzmann limit independently fixes the electron spin factor2.
    const double T=1e5,rho=1e-9,ne=he.mu_elec_inv()*NA*rho;
    const double lambda=h/std::sqrt(2*M_PI*me*kB*T);
    near(electrons.eval(T,rho,he).S,ne*kB/rho*(2.5-std::log(ne*lambda*lambda*lambda/2)),
         1e-4,"electrons: classical Sackur-Tetrode entropy with spin2");
  }

  // 4. Thermodynamic consistency: the Maxwell relation behind grad_ad.
  //    cp - cv = P delta^2 /(rho T chi_rho) must hold identically.
  {
    const double T = 3.0e6, rho = 1.0e-2;
    const auto s = eos.eval(T, rho, solar);
    const double lhs = s.cp - s.cv;
    // cp - cv = P chi_T^2 /(rho T chi_rho).  (Writing delta^2 here instead of
    // chi_T^2 is only right when chi_rho = 1, which is exactly the regime that
    // would hide the error.)
    const double rhs = s.P * s.chiT * s.chiT / (rho * T * s.chiRho);
    near(lhs, rhs, 1e-10, "consistency: cp - cv = P chi_T^2/(rho T chi_rho)");
  }

  // 5. Analytic derivatives must match centred differences of the code itself.
  {
    const double T = 2.0e6, rho = 1.0e-3, d = 1e-5;
    const auto s = eos.eval(T, rho, solar);
    const double Pp = eos.eval(T * (1 + d), rho, solar).P;
    const double Pm = eos.eval(T * (1 - d), rho, solar).P;
    near(s.chiT, (std::log(Pp) - std::log(Pm)) / (2 * d), 1e-6, "chi_T vs numerical");
    const double Rp = eos.eval(T, rho * (1 + d), solar).P;
    const double Rm = eos.eval(T, rho * (1 - d), solar).P;
    near(s.chiRho, (std::log(Rp) - std::log(Rm)) / (2 * d), 1e-6, "chi_rho vs numerical");
    const double Ep = eos.eval(T * (1 + d), rho, solar).E;
    const double Em = eos.eval(T * (1 - d), rho, solar).E;
    near(s.cv, (Ep - Em) / (2 * d * T), 1e-6, "c_v vs numerical");
  }

  // 6. The (T,P) inversion must return the density it was given.
  {
    const double T = 5.0e5, rho = 3.7e-3;
    const auto s = eos.eval(T, rho, solar);
    near(eos.rho_from_PT(T, s.P, solar), rho, 1e-10, "inversion: rho(T, P(T,rho)) = rho");
  }

  // 6b. Pressure convergence must resolve density, and unreachable pressures
  //     must not return the last unconverged iterate.
  {
    const double T = 1e6, rho = 1e-8;
    const auto s = eos.eval(T, rho, solar);
    near(eos.rho_from_PT(T, s.P, solar), rho, 2e-9,
         "radiation-dominated inversion converges in density");
    const double Pr = a_rad * std::pow(1e5, 4) / 3.0;
    bool rejected = true;
    for (double target : {0.0, -1.0, 0.5 * Pr, Pr, std::numeric_limits<double>::quiet_NaN()}) {
      bool threw = false;
      try { eos.rho_from_PT(1e5, target, solar); } catch (const std::exception&) { threw = true; }
      rejected = rejected && threw;
    }
    check(rejected, "unreachable or invalid pressures throw", rejected, 1.0, 0.0);
  }

  // A valid local root does not require a stable remote table endpoint.
  // Invalid sampled states and pressures outside the range still reject.
  {
    class BoundedGas final:public Eos {
     public:
      EosState eval(double T,double rho,const Composition&) const override {
        if(rho<.1 || rho>=50.)throw std::domain_error("unstable or unsupported test state");
        EosState s;s.P=T*rho;s.chiRho=1;return s;
      }
      std::optional<DensityRange> density_range(double,const Composition&) const override {
        return DensityRange{.1,100.};
      }
      const char* name() const override {return "bounded gas pressure test";}
    } bounded;
    near(bounded.rho_from_PT(100.,200.,solar,3.),2.,1e-12,
         "local pressure root avoids unstable distant edge");
    near(bounded.rho_from_PT(100.,200.,solar),2.,1e-12,
         "bounded pressure root also works without a guess");
    bool rejected=true;
    for(double target:{5.,6000.,20000.}) {
      bool threw=false;
      try{bounded.rho_from_PT(100.,target,solar,3.);}catch(const std::exception&){threw=true;}
      rejected &= threw;
    }
    check(rejected,"unsupported or unstable pressure roots reject",rejected,1.,0.);
  }

  // A pressure inversion must not confuse a masked starting guess with an
  // unsupported root. This mimics a parcel guess in an EOS overlap gap.
  {
    class MaskedGas final:public Eos {
     public:
      EosState eval(double T,double rho,const Composition&) const override {
        if(rho<.1 || rho>10 || (rho>=1.5 && rho<=1.6))
          throw std::domain_error("masked density in test EOS");
        EosState s;s.P=T*rho;s.chiRho=1;return s;
      }
      std::optional<DensityRange> density_range(double,const Composition&) const override {
        return DensityRange{.1,10.};
      }
      const char* name() const override {return "masked gas pressure test";}
    } masked;
    for(double target:{.5,2.}) {
      double recovered=0;
      try{recovered=masked.rho_from_PT(100.,100*target,solar,1.55);}catch(const std::exception&){}
      near(recovered,target,1e-12,"supported root recovered from a masked initial guess");
    }
    bool rejected=false;
    try{masked.rho_from_PT(100.,155.,solar,1.55);}catch(const std::exception&){rejected=true;}
    check(rejected,"a masked final density remains unsupported",rejected,1.,0.);
  }

  // 7. Composition bookkeeping.
  {
    const auto cs = solar_scaled(0.70, 0.014);
    near(cs.sum(), 1.0, 1e-12, "composition: mass fractions sum to one");
    near(cs.Z(), 0.014, 1e-12, "composition: Z as requested");
    near(cs.h1(), 0.70, 1e-12, "composition: X as requested");
  }

  // 8. The composable assembly must reproduce the monolithic one exactly.
  //    This is what makes it safe to add Coulomb, crystallisation and phase
  //    separation later as further terms: the sum of the present three is
  //    provably the whole of the present physics.
  {
    CompositeEos ceos;
    const double pts[][2] = {{1.0e5, 1.0e-4}, {3.0e6, 1.0e-2},
                             {1.0e6, 1.0e4},  {1.0e6, 1.0e8}, {3.0e6, 3.0e5}};
    double worst = 0.0;
    for (const auto& pt : pts) {
      const auto a = eos.eval(pt[0], pt[1], solar);
      const auto b = ceos.eval(pt[0], pt[1], solar);
      worst = std::max(worst, std::abs(a.P - b.P) / a.P);
      worst = std::max(worst, std::abs(a.grad_ad - b.grad_ad) / a.grad_ad);
      worst = std::max(worst, std::abs(a.Gamma1 - b.Gamma1) / a.Gamma1);
    }
    check(worst < 1e-12, "composite == monolithic over 5 regimes", worst, 0.0, 1e-12);
    check(ceos.size() == 3, "composite carries three terms",
          static_cast<double>(ceos.size()), 3.0, 0.0);
  }

  // 9. Transport derivatives come from component Hessians, including the
  //    implicit electron chemical potential. Compare to ordinary EOS calls.
  {
    CompositeEos ceos;
    constexpr double step = 3e-4;
    const double points[][2] = {{1e5, 1e-4}, {1e8, 1e-6}, {6e6, 80},
                                {1e6, 1e4}, {3e6, 3e5}, {1e6, 1e8}};
    double worst = 0.0;
    for (const auto& point : points) {
      const double T = point[0], rho = point[1];
      const auto r = ceos.eval_with_derivatives(T, rho, solar);
      const auto& s = r.state;
      const auto tp = ceos.eval(T * std::exp(step), rho, solar);
      const auto tm = ceos.eval(T * std::exp(-step), rho, solar);
      const auto rp = ceos.eval(T, rho * std::exp(step), solar);
      const auto rm = ceos.eval(T, rho * std::exp(-step), solar);
      const double error = std::max({
          std::abs(r.dcp_dlnT - (tp.cp - tm.cp) / (2 * step)) / s.cp,
          std::abs(r.dcp_dlnRho - (rp.cp - rm.cp) / (2 * step)) / s.cp,
          std::abs(r.ddelta_dlnT - (tp.delta - tm.delta) / (2 * step)) / s.delta,
          std::abs(r.ddelta_dlnRho - (rp.delta - rm.delta) / (2 * step)) / s.delta,
          std::abs(r.dgrad_ad_dlnT - (tp.grad_ad - tm.grad_ad) / (2 * step)) / s.grad_ad,
          std::abs(r.dgrad_ad_dlnRho - (rp.grad_ad - rm.grad_ad) / (2 * step)) / s.grad_ad,
          std::abs(r.dE_dlnRho - (rp.E - rm.E) / (2 * step)) / s.E});
      std::printf("       transport derivatives T=%g rho=%g, error %.3e\n", T, rho, error);
      worst = std::max(worst, error);
    }
    check(worst < 2e-5, "EOS transport derivatives over six regimes", worst, 0.0, 2e-5);

    const auto r = ceos.eval_with_derivatives(1e8, 1e-6, solar);
    near(r.dcp_dlnT / r.state.cp, 6.0, 1e-5, "radiation limit: cp scales as T^6");
    near(r.dcp_dlnRho / r.state.cp, -2.0, 1e-5, "radiation limit: cp scales as rho^-2");
    near(r.ddelta_dlnT / r.state.delta, 3.0, 1e-5, "radiation limit: delta scales as T^3");
    near(r.ddelta_dlnRho / r.state.delta, -1.0, 1e-5, "radiation limit: delta scales as rho^-1");
  }

  std::printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "ALL PASS",
              failures, failures == 1 ? "" : "s");
  return failures ? 1 : 0;
}

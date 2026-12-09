#include "ember/stellar_seed.hpp"
#include "ember/atmosphere_grid.hpp"
#include "ember/atmosphere_deuterium.hpp"
#include "ember/atmosphere_helium_isotope.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

using namespace ember;
namespace {
int failures{};
void check(bool v, const char *message) {
  std::printf("[%s] %s\n", v ? "PASS" : "FAIL", message);
  if (!v)
    ++failures;
}
bool near(double a, double b, double tol = 1e-10) {
  return std::abs(a - b) <= tol * std::max({1., std::abs(a), std::abs(b)});
}
template <class F> bool throws(F &&f) {
  try {
    f();
  } catch (const std::exception &) {
    return true;
  }
  return false;
}
class Gas final : public Eos {
public:
  EosState eval(double t, double rho, const Composition &c) const override {
    EosState e{};
    const double pg = constants::R_gas * c.mu_ions_inv() * rho * t;
    const double pr = constants::a_rad * std::pow(t, 4) / 3;
    e.P = pg + pr;
    e.chiT = (pg + 4 * pr) / e.P;
    e.chiRho = pg / e.P;
    return e;
  }
  const char *name() const override { return "synthetic atmosphere test gas"; }
};
double temperature(double x, double y, double t, double g) {
  return .25 + .95 * t + .02 * g + .1 * x - .2 * y + .04 * x * y * t * g;
}
double pressure(double x, double y, double t, double g) {
  return 5. + .2 * t + .3 * g - .4 * x + .15 * y - .03 * x * y * t * g;
}
std::string fixture(int version = 1, int missing = -1, bool extended = false,
                    bool hydrogen_plane = false) {
  const auto c = solar_scaled(.7, .02);
  std::ostringstream s;
  s << std::setprecision(17);
  s << "EMBER_COMPOSITION_ATMOSPHERE " << version << "\nsource \"synthetic multiaffine "
       "fixture, not physical data\"\n"
       "approximation \"test source\"\nbasis baryon_mass\ntau 100\nmetals";
  for (std::size_t j = METAL_BEGIN; j < METAL_END; ++j)
    s << ' ' << c.X[j];
  if (version == 3)
    s << "\nmetal_tolerance 1e-16";
  s << "\nhydrogen 3 .4 .55 .7\n"
    << (version == 3 ? "helium3_fraction 2 0 .95" : "helium3 2 0 .12")
    << "\nlog_teff "
    << (extended ? "3 3.4 3.6 3.8" : "2 3.4 3.6")
    << "\nlog_g 2 4.5 5.5\ndata\n";
  const auto temperatures = extended ? std::vector<double>{3.4, 3.6, 3.8}
                                     : std::vector<double>{3.4, 3.6};
  int index = 0;
  for (double x : {.4, .55, .7})
    for (double y : {0., version == 3 ? .95 : .12})
      for (double t : temperatures)
        for (double g : {4.5, 5.5}) {
          if (version >= 2) {
            if (index++ == missing || (hydrogen_plane && x != .55)) {
              s << "0\n";
              continue;
            }
            s << "1 ";
          }
          s << temperature(x, y, t, g) << ' ' << pressure(x, y, t, g) << '\n';
        }
  return s.str();
}
std::string fixed_fixture(bool hole=false,bool extended=false,bool bad_vertex=false) {
  std::ostringstream s;s<<std::setprecision(17);
  s<<"EMBER_COMPOSITION_ATMOSPHERE 4\nsource \"fixed isotope test\"\napproximation \"test source\"\nbasis baryon_mass\ntau 100\nmetals 0 0 0 0 0\nmetal_tolerance 0\n"
    <<"hydrogen 3 .4 .55 .7\nhelium3 1 0\nlog_teff "
    <<(extended?"3 3.4 3.6 3.8":"2 3.4 3.6")<<"\nlog_g 2 4.5 5.5\ndata\n";
  for(double x:{.4,.55,.7})for(double t:(extended?std::vector<double>{3.4,3.6,3.8}:std::vector<double>{3.4,3.6}))
    for(double g:{4.5,5.5}) {
      if(bad_vertex && x==.4 && t==3.4 && g==4.5)s<<"0\n";
      else s<<"1 "<<temperature(x,0,t,g)<<' '<<pressure(x,0,t,g)<<'\n';
    }
  s<<"cells\n";
  for(int h=0;h<2;++h)for(int t=0;t<(extended?2:1);++t)s<<(!(hole && h==1 && t==0))<<'\n';
  return s.str();
}
} // namespace
int main() {
  Gas eos;
  const auto proxy = CompositionAtmosphereGrid::Mixture::allow_documented_proxy;
  std::istringstream in(fixture());
  CompositionAtmosphereGrid grid(eos, in, proxy);
  {
    auto edge = solar_scaled(.7, .02);
    edge.basis = AbundanceBasis::baryon_mass;
    const double t = std::pow(10.,3.5), g = 1e5;
    const auto exact = grid.eval(t,g,edge);
    auto rounded = edge;
    for (int i=0;i<6;++i) rounded.X[0] = std::nextafter(rounded.X[0],1.);
    rounded.X[2] -= rounded.X[0]-edge.X[0];
    check(grid.covers(t,g,rounded), "closed outer edge accepts composition roundoff");
    const auto value = grid.eval(t,g,rounded);
    check(value.T==exact.T && value.P==exact.P,
          "outer roundoff uses the source edge without extrapolating T or P");
    auto deuterium = rounded;
    deuterium[Species::H2]=3e-5; deuterium.X[0]-=3e-5;
    TraceDeuteriumAtmosphere isotopes(eos,grid);
    const auto mapped = isotopes.eval(t,g,deuterium);
    check(mapped.T==exact.T && mapped.P==exact.P &&
          near(eos.eval(mapped.T,mapped.rho,deuterium).P,mapped.P),
          "rounded hydrogen-isotope sum keeps the actual composition in density");
    auto outside=edge; outside.X[0]+=1e-12; outside.X[2]-=1e-12;
    check(!grid.covers(t,g,outside) && throws([&]{grid.eval(t,g,outside);}),
          "roundoff handling still rejects a genuinely out-of-range abundance");
  }
  {
    std::istringstream fi(fixed_fixture()),hi(fixed_fixture(true)),ei(fixed_fixture(true,true));
    CompositionAtmosphereGrid fixed(eos,fi,proxy),masked(eos,hi,proxy),extended(eos,ei,proxy);
    auto comp=solar_scaled(.5,0.);comp.basis=AbundanceBasis::baryon_mass;
    const double t=std::pow(10.,3.5),g=1e5;
    const auto q=fixed.eval(t,g,comp);const auto d=fixed.composition_response(t,g,comp);
    HeliumIsotopeAtmosphere isotope(eos,fixed,.02,1e-10);
    auto actual=comp;actual.metal_inventory=MetalInventory::gs98;
    actual[Species::He3]=.01;actual[Species::He4]-=.01;
    const auto mapped=isotope.eval(t,g,actual);const double scale=1+.01/3;
    check(near(std::log10(mapped.T),temperature(.5/scale,0,3.5,5-std::log10(scale)))
        && near(std::log10(mapped.Pgas),pressure(.5/scale,0,3.5,5-std::log10(scale))),
        "isotope mapping preserves the H/He number ratio and rescales source gravity");
    check(near(eos.eval(mapped.T,mapped.rho,actual).P,mapped.P),"isotope mapping uses the actual composition for density");
    const auto ip=isotope.eval(t*std::exp(1e-5),g,actual),im=isotope.eval(t*std::exp(-1e-5),g,actual);
    check(near(mapped.dlnT_dlnTeff,std::log(ip.T/im.T)/2e-5,1e-8),"isotope mapping preserves thermal derivatives");
    auto bad=actual;bad[Species::H2]=1e-6;bad[Species::He4]-=1e-6;
    check(throws([&]{isotope.eval(t,g,bad);}),"isotope mapping rejects unsupported deuterium");
    bad=actual;bad[Species::He3]=.021;bad[Species::He4]-=.011;
    check(throws([&]{isotope.eval(t,g,bad);}),"isotope mapping enforces its abundance limit");
    check(near(std::log10(q.T),temperature(.5,0,3.5,5.)) && near(std::log10(q.Pgas),pressure(.5,0,3.5,5.)),
          "fixed He3 axis interpolates the measured three-dimensional source");
    check(std::isnan(d.dlnT_dX3) && std::isnan(d.dlnP_dX3) && std::isfinite(d.dlnT_dXH),
          "fixed isotope axis does not invent an isotope derivative");
    auto off=comp;off.X[1]=1e-12;off.X[2]-=1e-12;
    check(!fixed.covers(t,g,off) && throws([&]{fixed.eval(t,g,off);}),"fixed isotope axis rejects off-plane composition");
    off=comp;off.X[1]=1e-20;
    check(!fixed.covers(t,g,off),"zero isotope edge does not erase tiny physical traces");
    auto c=solar_scaled(.6,0.);c.basis=comp.basis;
    check(fixed.covers(t,g,c) && !masked.covers(t,g,c) && throws([&]{masked.eval(t,g,c);}),
          "cell mask excludes a hole even when all its vertices exist");
    c=solar_scaled(.55,0.);c.basis=comp.basis;
    check(masked.covers(t,g,c) && near(masked.eval(t,g,c).T,fixed.eval(t,g,c).T),
          "masked table retains the complete incident cell at a closed edge");
    constexpr double h=1e-6;
    const auto lo=fixed.eval(t*std::exp(-h),g,comp),up=fixed.eval(t*std::exp(h),g,comp);
    check(near(q.dlnT_dlnTeff,std::log(up.T/lo.T)/(2*h),1e-8),"fixed-axis thermal derivative matches its interpolant");
    auto ca=solar_scaled(.55-h,0.),cb=solar_scaled(.55+h,0.);ca.basis=cb.basis=comp.basis;
    check(std::abs(std::log(fixed.eval(t,g,ca).T/fixed.eval(t,g,cb).T))<1e-6,"shared vertices retain continuous cell faces");
    check(extended.check_temperature_extension(masked)==6,"temperature extension preserves fixed axes and cell masks");
    check(throws([&]{std::istringstream in(fixed_fixture(false,false,true));CompositionAtmosphereGrid bad(eos,in,proxy);}),
          "a supported cell cannot refer to a missing source vertex");
    check(throws([&]{std::istringstream in(fixed_fixture(false,true));CompositionAtmosphereGrid bad(eos,in,proxy);bad.check_temperature_extension(masked);}),
          "temperature extension cannot fill an old unsupported cell");
  }
  const auto bounds = grid.support();
  check(bounds.hydrogen == std::array{.4, .7} &&
            bounds.helium3 == std::array{0., .12} &&
            near(bounds.teff[0], std::pow(10., 3.4)) &&
            near(bounds.gravity[1], std::pow(10., 5.5)),
        "physical support exposed for initialization without extrapolation");
  auto c = solar_scaled(.51, .02);
  c.basis = AbundanceBasis::baryon_mass;
  c.X[1] = .08;
  c.X[2] -= .08;
  const double t = std::pow(10., 3.47), g = std::pow(10., 5.14);
  const auto s = grid.eval(t, g, c);
  std::istringstream hot_input(fixture(2, -1, true)), hot_missing_input(fixture(2, 0, true));
  CompositionAtmosphereGrid hot(eos, hot_input, proxy), hot_missing(eos, hot_missing_input, proxy);
  check(hot.check_temperature_extension(grid) == 12,
        "a hotter extension retains all original source states");
  const auto unchanged = hot.eval(t, g, c);
  check(unchanged.T == s.T && unchanged.Pgas == s.Pgas && unchanged.rho == s.rho &&
            hot.composition_response(t, g, c).dlnT_dXH ==
                grid.composition_response(t, g, c).dlnT_dXH,
        "appended temperature rows preserve values and derivatives in the old cells");
  check(throws([&] { grid.check_temperature_extension(hot); }) &&
            throws([&] { grid.check_temperature_extension(grid); }) &&
            throws([&] { hot_missing.check_temperature_extension(grid); }),
        "truncation, unchanged tables and removal of an old source state are rejected");
  auto changed_text = fixture(2, -1, true);
  const auto old_pressure = changed_text.find("\ndata\n") + 6;
  changed_text.insert(old_pressure + 2, "1");
  std::istringstream changed_input(changed_text);
  check(throws([&] {
          CompositionAtmosphereGrid changed(eos, changed_input, proxy);
          changed.check_temperature_extension(grid);
        }), "altered original boundary data cannot be called an extension");
  changed_text = fixture(2, -1, true);
  changed_text.replace(changed_text.find("tau 100"), 7, "tau 101");
  std::istringstream depth_input(changed_text);
  CompositionAtmosphereGrid depth(eos, depth_input, proxy);
  check(throws([&] { depth.check_temperature_extension(grid); }),
        "changed matching depth cannot be called an extension");

  std::istringstream complete_input(fixture(2)), partial_input(fixture(2, 0));
  CompositionAtmosphereGrid complete(eos, complete_input, proxy);
  CompositionAtmosphereGrid partial(eos, partial_input, proxy);
  const auto identical = complete.eval(t, g, c);
  check(!grid.has_missing_states() && !complete.has_missing_states() &&
            partial.has_missing_states() && identical.T == s.T &&
            identical.P == s.P && identical.dlnP_dlng == s.dlnP_dlng,
        "version-2 complete source preserves the original interpolant exactly");
  check(!partial.covers(t, g, c) && throws([&] { partial.eval(t, g, c); }) &&
            throws([&] { partial.composition_response(t, g, c); }),
        "missing source corner rejects both values and composition responses");
  check(!partial.covers(std::pow(10., 3.6), g, c),
        "zero value weight cannot hide a missing derivative corner");
  {
    std::istringstream plane_input(fixture(2,-1,false,true));
    CompositionAtmosphereGrid plane(eos,plane_input,proxy);
    auto pc=c;pc.X[2]+=pc.X[0]-.55;pc.X[0]=.55;
    const auto a=plane.eval(t,g,pc),b=grid.eval(t,g,pc);
    check(plane.covers(t,g,pc) && near(a.T,b.T) && near(a.P,b.P),
          "exact hydrogen plane supplies atmosphere values without unused adjacent columns");
    const double h=1e-5;
    const auto tp=plane.eval(t*std::exp(h),g,pc),tm=plane.eval(t*std::exp(-h),g,pc);
    const auto gp=plane.eval(t,g*std::exp(h),pc),gm=plane.eval(t,g*std::exp(-h),pc);
    check(near(std::log(tp.T/tm.T)/(2*h),a.dlnT_dlnTeff,1e-8) &&
          near(std::log(gp.T/gm.T)/(2*h),a.dlnT_dlng,1e-8) &&
          near(std::log(tp.P/tm.P)/(2*h),a.dlnP_dlnTeff,1e-8) &&
          near(std::log(gp.P/gm.P)/(2*h),a.dlnP_dlng,1e-8),
          "exact hydrogen plane retains measured temperature and gravity derivatives");
    check(throws([&]{plane.composition_response(t,g,pc);}),
          "exact hydrogen plane does not invent composition derivatives");
    for(double x:{std::nextafter(.55,0.),std::nextafter(.55,1.)}) {
      auto outside=pc;outside.X[2]+=outside.X[0]-x;outside.X[0]=x;
      check(!plane.covers(t,g,outside),"hydrogen plane cannot extrapolate even one ULP");
    }
    std::istringstream missing_input(fixture(2,8,false,true));
    CompositionAtmosphereGrid missing(eos,missing_input,proxy);
    check(!missing.covers(t,g,pc),"hydrogen plane still requires every thermal derivative corner");
  }
  std::istringstream edge_input(fixture(2, 16));
  CompositionAtmosphereGrid edge(eos, edge_input, proxy);
  auto knot = solar_scaled(.55, .02);
  knot.basis = AbundanceBasis::baryon_mass;
  knot.X[1] = .08;
  knot.X[2] -= .08;
  const auto closed = edge.eval(t, g, knot);
  check(edge.covers(t, g, knot) &&
            near(closed.T, grid.eval(t, g, knot).T) &&
            near(edge.composition_response(t, g, knot).dlnT_dXH,
                 grid.composition_response(t, g, knot).dlnT_dXH),
        "exact knot retains the complete incident cell and its one-sided derivatives");
  knot.X[0] += 1e-8;
  knot.X[2] -= 1e-8;
  check(!edge.covers(t, g, knot),
        "incident-cell selection cannot extrapolate across an unsupported edge");
  auto supported = c;
  supported.X[2] -= .09;
  supported.X[0] += .09;
  check(hot_missing.check_temperature_extension(partial) == 12 &&
            throws([&] { hot.check_temperature_extension(partial); }),
        "extension retains missing old states instead of filling unverified cells");
  const auto intact = partial.eval(t, g, supported), old = grid.eval(t, g, supported);
  check(partial.covers(t, g, supported) && intact.T == old.T &&
            intact.P == old.P && intact.dlnT_dlnTeff == old.dlnT_dlnTeff &&
            intact.dlnP_dlng == old.dlnP_dlng,
        "a missing state leaves other complete cells and their derivatives unchanged");
  const double radius = .15 * constants::Rsun;
  PPChains nuclear;
  const auto seed = example::stellar_seed(64, .1 * constants::Msun, radius, c,
                                          nuclear, grid, 1.5, 2800);
  const double seed_teff = std::pow(
      seed.y.back().L / (4 * M_PI * constants::sigma_SB * radius * radius),
      .25);
  check(near(seed_teff, 2800) && seed.m.back() == seed.M,
        "bounded-grid trial luminosity and baryonic mass initialization");
  check(near(std::log10(s.T), temperature(.51, .08, 3.47, 5.14)) &&
            near(std::log10(s.Pgas), pressure(.51, .08, 3.47, 5.14)),
        "independent 4D multiaffine states");
  check(near(eos.eval(s.T, s.rho, c).P, s.P) && s.tau == 100,
        "actual-composition EOS inversion and matching depth");
  constexpr double h = 1e-5;
  const auto tp = grid.eval(t * std::exp(h), g, c),
             tm = grid.eval(t * std::exp(-h), g, c);
  const auto gp = grid.eval(t, g * std::exp(h), c),
             gm = grid.eval(t, g * std::exp(-h), c);
  check(near(s.dlnT_dlnTeff, std::log(tp.T / tm.T) / (2 * h), 1e-8) &&
            near(s.dlnP_dlnTeff, std::log(tp.P / tm.P) / (2 * h), 1e-8) &&
            near(s.dlnT_dlng, std::log(gp.T / gm.T) / (2 * h), 1e-8) &&
            near(s.dlnP_dlng, std::log(gp.P / gm.P) / (2 * h), 1e-8),
        "four thermal/gravity derivatives including radiation");
  const auto response = grid.composition_response(t, g, c);
  for (std::size_t k = 0; k < 2; ++k) {
    auto a = c, b = c;
    a.X[k] += h;
    a.X[2] -= h;
    b.X[k] -= h;
    b.X[2] += h;
    const auto sa = grid.eval(t, g, a), sb = grid.eval(t, g, b);
    check(near(k == 0 ? response.dlnT_dXH : response.dlnT_dX3,
               std::log(sa.T / sb.T) / (2 * h), 1e-8) &&
              near(k == 0 ? response.dlnP_dXH : response.dlnP_dX3,
                   std::log(sa.P / sb.P) / (2 * h), 1e-8),
          "composition derivative along conserved baryonic substitution");
  }
  for (double x : {.4, .55, .7})
    for (double y : {0., .12}) {
      auto a = solar_scaled(x, .02);
      a.basis = c.basis;
      a.X[1] = y;
      a.X[2] -= y;
      for (double lt : {3.4, 3.6})
        for (double lg : {4.5, 5.5}) {
          const auto v = grid.eval(std::pow(10., lt), std::pow(10., lg), a);
          check(near(std::log10(v.T), temperature(x, y, lt, lg)),
                "source knot and closed edges reproduced");
        }
    }
  check(throws([&] { grid.eval(1e3, g, c); }) &&
            throws([&] { grid.eval(t, 1e6, c); }),
        "no Teff/gravity extrapolation");
  auto bad = c;
  bad.basis = AbundanceBasis::atomic_mass;
  check(!grid.covers(t, g, bad), "abundance basis enforced");
  bad = c;
  bad.X[0] = .3;
  bad.X[2] += .21;
  check(!grid.covers(t, g, bad), "no composition extrapolation");
  bad = c;
  bad.X[3] += 1e-7;
  bad.X[2] -= 1e-7;
  check(!grid.covers(t, g, bad), "metal pattern enforced");
  bad = c;
  bad.X[2] -= .01;
  check(!grid.covers(t, g, bad), "normalization enforced");
  bad = c;
  bad.X[0] = std::numeric_limits<double>::quiet_NaN();
  check(!grid.covers(t, g, bad), "nonfinite composition rejected");
  check(throws([&] {
          std::istringstream f(fixture());
          CompositionAtmosphereGrid rejected(eos, f);
        }),
        "source approximations require explicit selection");
  for (const auto &malformed :
       {fixture() + "extra", fixture().substr(0, fixture().size() - 35)})
    check(throws([&] {
            std::istringstream f(malformed);
            CompositionAtmosphereGrid rejected(eos, f, proxy);
          }),
          "truncated or trailing source states rejected");

  std::istringstream fraction_input(fixture(3)), fraction_missing_input(fixture(3, 0));
  CompositionAtmosphereGrid fraction(eos, fraction_input, proxy);
  CompositionAtmosphereGrid fraction_missing(eos, fraction_missing_input, proxy);
  auto fc = solar_scaled(.51, .02);
  fc.basis = AbundanceBasis::baryon_mass;
  fc.X[1] = .47 * .4;
  fc.X[2] -= fc.X[1];
  const auto fs = fraction.eval(t, g, fc);
  check(near(std::log10(fs.T), temperature(.51, .4, 3.47, 5.14)) &&
            near(std::log10(fs.Pgas), pressure(.51, .4, 3.47, 5.14)) &&
            near(eos.eval(fs.T, fs.rho, fc).P, fs.P),
        "helium-fraction grid interpolates physical composition and inverts actual EOS");
  check(near(fraction.support().helium3[1], .95 * .58) &&
            !fraction_missing.covers(t, g, fc) &&
            throws([&] { fraction_missing.composition_response(t, g, fc); }),
        "fraction support reports mass-fraction bounds and preserves missing-stencil rejection");
  const auto fr = fraction.composition_response(t, g, fc);
  for (std::size_t k = 0; k < 2; ++k) {
    constexpr double dh = 1e-6;
    auto plus = fc, minus = fc;
    plus.X[k] += dh; plus.X[2] -= dh;
    minus.X[k] -= dh; minus.X[2] += dh;
    const auto sp = fraction.eval(t, g, plus), sm = fraction.eval(t, g, minus);
    check(near(k == 0 ? fr.dlnT_dXH : fr.dlnT_dX3,
               std::log(sp.T / sm.T) / (2 * dh), 2e-8) &&
              near(k == 0 ? fr.dlnP_dXH : fr.dlnP_dX3,
                   std::log(sp.P / sm.P) / (2 * dh), 2e-8),
          "fraction-coordinate chain rule matches conserved physical substitutions");
  }
  const auto ftp = fraction.eval(t * std::exp(h), g, fc);
  const auto ftm = fraction.eval(t * std::exp(-h), g, fc);
  check(near(fs.dlnT_dlnTeff, std::log(ftp.T / ftm.T) / (2 * h), 1e-8) &&
            near(fs.dlnP_dlnTeff, std::log(ftp.P / ftm.P) / (2 * h), 1e-8),
        "fraction coordinates preserve thermal derivatives including radiation");
  for (double x : {.4, .55, .7})
    for (double f3 : {0., .95}) {
      auto a = solar_scaled(x, .02);
      a.basis = AbundanceBasis::baryon_mass;
      a.X[1] = a.X[2] * f3;
      a.X[2] -= a.X[1];
      check(fraction.covers(t, g, a) &&
                near(std::log10(fraction.eval(t, g, a).T),
                     temperature(x, f3, 3.47, 5.14)),
            "fraction-grid composition corners remain physical and reproducible");
    }
  auto high_f3 = fc;
  high_f3.X[1] = .47 * .96;
  high_f3.X[2] = .47 - high_f3.X[1];
  check(!fraction.covers(t, g, high_f3), "no helium-fraction extrapolation");
  auto wrong_metal = fc;
  wrong_metal.X[3] += 1e-14;
  wrong_metal.X[2] -= 1e-14;
  check(!fraction.covers(t, g, wrong_metal), "explicit tighter metal tolerance enforced");
  std::istringstream fraction_hot_input(fixture(3, -1, true));
  CompositionAtmosphereGrid fraction_hot(eos, fraction_hot_input, proxy);
  check(fraction_hot.check_temperature_extension(fraction) == 12 &&
            throws([&] { fraction_hot.check_temperature_extension(grid); }),
        "temperature extension preserves composition-coordinate convention");
  auto zero_helium_text = fixture(3);
  zero_helium_text.replace(zero_helium_text.find(".4 .55 .7"), 9, ".4 .55 .98");
  check(throws([&] {
          std::istringstream f(zero_helium_text);
          CompositionAtmosphereGrid rejected(eos, f, proxy);
        }), "fraction coordinates reject undefined zero-helium corners");
  return failures ? 1 : 0;
}

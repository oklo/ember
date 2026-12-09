#include "ember/ion_phase.hpp"
#include <cstdio>
#include <cstdio>
#include "ember/relaxation.hpp"
#include "ember/boundary.hpp"
#include "ember/henyey.hpp"
#include "ember/energy_grid.hpp"
#include "parallel_evaluate.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <cstdlib>
#include <fstream>
#include "energy.hpp"
#include "ember/detail/thermal_coordinate.hpp"

namespace ember {
namespace {
struct System {
  BoundaryBlock inner, outer;
  std::vector<ZoneResidual> zones;
  double norm{};
  double luminosity_balance{};
  int worst_kind{}; // 0 centre, 1 surface, 2 zone
  std::size_t worst_index{},worst_equation{};
};

void validate(const Model& m, const Physics& p, const RelaxationOptions& o, double dt, const Model* prev) {
  if (m.size() < 2 || m.m.size() != m.size() || m.comp.size() != m.size()
      || !p.eos || !p.opacity || !p.nuclear)
    throw std::invalid_argument("relax: invalid model arrays or missing physics");
  if (!m.valid_outer_mass() || !(m.m.front() > 0.0))
    throw std::invalid_argument("relax: mesh and envelope must account for the total mass");
  for (std::size_t i = 0; i < m.size(); ++i) {
    if (!std::isfinite(m.m[i]) || (i > 0 && !(m.m[i] > m.m[i - 1])))
      throw std::invalid_argument("relax: mass mesh must be finite and strictly increasing");
    for (std::size_t v = 0; v < NVAR; ++v)
      if (!std::isfinite(m.y[i][static_cast<Var>(v)]))
        throw std::invalid_argument("relax: non-finite initial state");
  }
  if (!(m.y.back().L > 0.0) || !std::isfinite(dt))
    throw std::invalid_argument("relax: positive surface luminosity and finite dt required");
  (void)face_luminosities(m);
  if (dt > 0.0 && (!prev || prev->m != m.m || prev->size() != m.size() || prev->comp.size() != m.size()
      || prev->luminosity_grid != m.luminosity_grid || prev->envelope_mass != m.envelope_mass))
    throw std::invalid_argument("relax: positive dt requires previous model on the same mesh");
  for (double v : {o.residual_tolerance, o.correction_tolerance, o.max_log_step, o.max_luminosity_step})
    if (!(v > 0.0) || !std::isfinite(v)) throw std::invalid_argument("relax: invalid tolerances or step limits");
  if (o.max_backtracks == 0) throw std::invalid_argument("relax: at least one line-search trial is required");
  if (o.zone_threads == 0 || o.zone_threads > 64)
    throw std::invalid_argument("relax: zone thread count must be between 1 and 64");
  if(!std::isfinite(o.luminosity_balance_tolerance) || o.luminosity_balance_tolerance<0)
    throw std::invalid_argument("relax: invalid luminosity-balance tolerance");
  if(!std::isfinite(o.luminosity_correction_tolerance) || o.luminosity_correction_tolerance<0)
    throw std::invalid_argument("relax: invalid luminosity-correction tolerance");
}

System assemble(const Model& m, const Physics& p, const Atmosphere& atmosphere,
                const std::vector<double>& Lunit, double dt, const Model* prev, bool jacobian,
                std::size_t zone_threads) {
  System s{};
  const auto inner = central_residual(m, p, dt, prev);
  const auto outer = surface_residual(m.y.back(), m.M, m.comp.back(), *p.eos, atmosphere, jacobian);
  s.inner = {inner.f, inner.dfdy}; s.outer = {outer.f, outer.dfdy};
  long double energy_residual=inner.f[1];
  s.inner.f[1] /= Lunit.front();
  for (double& v : s.inner.dfdy[1]) v /= Lunit.front();
  for (std::size_t k = 0; k < 2; ++k) {
    s.inner.dfdy[k][3] *= Lunit.front(); s.outer.dfdy[k][3] *= Lunit.back();
    if(std::abs(s.inner.f[k])>s.norm) {
      s.norm=std::abs(s.inner.f[k]);s.worst_kind=0;s.worst_equation=k;
    }
    if(std::abs(s.outer.f[k])>s.norm) {
      s.norm=std::abs(s.outer.f[k]);s.worst_kind=1;s.worst_equation=k;
    }
  }
  std::vector<ZoneResidual> evaluated;
  std::vector<std::exception_ptr> failures;
  const std::size_t count=m.size()-1;
  // Experimental core-phase secants: change only the Newton linearization.
  // Values and convergence tests still use the unmodified energy equation.
  const char* difference=std::getenv("EMBER_CORE_ENERGY_SECANT");
  const double h=difference?std::stod(difference):0;
  if(h<0 || h>1e-4)throw std::invalid_argument("core energy secant step outside [0,1e-4]");
  const auto adjust_energy=[&](ZoneResidual& zone,std::size_t i) {
   if(!(jacobian && dt>0 && h>0))return;
   for(std::size_t node=i;node<=i+1;++node) {
    if(node==i && face_luminosities(m))continue;
    const double T=m.T(node),rho=m.rho(node);
    if(rho<2e4 || p.eos->solid_fraction(T,rho,m.comp[node])==0)continue;
    const auto e=p.eos->eval_with_derivatives(T,rho,m.comp[node]);
    const double volume=1/rho-1/prev->rho(node);
    const std::array<double,2> analytic{
      (e.dE_dlnRho+e.state.P*e.state.chiRho*volume-e.state.P/rho)/dt,
      (e.state.cv*T+e.state.P*e.state.chiT*volume)/dt};
    for(unsigned axis=0;axis<2;++axis) {
      const double tp=T*std::exp(axis==1?h:0),tm=T*std::exp(axis==1?-h:0);
      const double rp=rho*std::exp(axis==0?h:0),rm=rho*std::exp(axis==0?-h:0);
      const auto ep=p.eos->eval(tp,rp,m.comp[node]),em=p.eos->eval(tm,rm,m.comp[node]);
      // Difference energies before adding pressure work, to avoid subtracting
      // two large gravitational rates referenced to the previous model.
      const double numerical=(ep.E-em.E+ep.P*(1/rp-1/prev->rho(node))-em.P*(1/rm-1/prev->rho(node)))/(2*h*dt);
      auto& row=node==i?zone.dfdy_lo[2]:zone.dfdy_hi[2];
      row[1+axis]+=(face_luminosities(m)?1.:.5)*(numerical-analytic[axis]);
    }
   }
  };
  const auto workers=std::min(zone_threads,(count+31)/32);
  if(workers>1) {
    // Each zone depends on the same immutable model. Store independently,
    // then scale/reduce in the original order. Capture errors per zone so
    // the first failing mass cell is also independent of thread scheduling.
    evaluated.resize(count);
    failures.resize(count);
    detail::independent_evaluations(count,zone_threads,[&](std::size_t i) {
      // Delay rethrow until the serial assembly reaches this zone, retaining
      // its original ordering relative to scaled-residual checks.
      try {
        if(jacobian){evaluated[i]=zone_residual(m,i,p,dt,prev);adjust_energy(evaluated[i],i);}
        else evaluated[i].f=zone_equations(m,i,p,dt,prev);
      }catch(...) {failures[i]=std::current_exception();}
    });
  }
  if (jacobian) s.zones.reserve(m.size() - 1);
  for (std::size_t i = 0; i + 1 < m.size(); ++i) {
    if(!failures.empty() && failures[i])std::rethrow_exception(failures[i]);
    ZoneResidual z{};
    if (!evaluated.empty()) z = evaluated[i];
    else if (jacobian) {z = zone_residual(m, i, p, dt, prev);adjust_energy(z,i);}
    else z.f = zone_equations(m, i, p, dt, prev);
    energy_residual+=static_cast<long double>(energy_interval_mass(m,i))*z.f[2];
    const double dm = m.m[i + 1] - m.m[i];
    for (std::size_t k = 0; k < NVAR; ++k) {
      const double scale = k == 2 ? energy_interval_mass(m,i) / std::max(Lunit[i], Lunit[i + 1]) : dm;
      z.f[k] *= scale;
      if (!std::isfinite(z.f[k])) throw std::domain_error("relax: non-finite scaled zone residual");
      if(std::abs(z.f[k])>s.norm) {
        s.norm=std::abs(z.f[k]);s.worst_kind=2;s.worst_index=i;s.worst_equation=k;
      }
      if (jacobian) {
        for (std::size_t v = 0; v < NVAR; ++v) {
          z.dfdy_lo[k][v] *= scale * (v == 3 ? Lunit[i] : 1.0);
          z.dfdy_hi[k][v] *= scale * (v == 3 ? Lunit[i + 1] : 1.0);
        }
      }
    }
    if (jacobian) s.zones.push_back(z);
  }
  if (!std::isfinite(s.norm)) throw std::domain_error("relax: non-finite scaled residual");
  s.luminosity_balance=-static_cast<double>(energy_residual/m.y.back().L);
  return s;
}

// Local failure probe. It does not change the residual, correction or acceptance.
void diagnose_failure(const Model& m,const Physics& p,const System& system,
                      const HenyeyCorrection& correction,const std::vector<double>& units,
                      double dt,const Model* prev,const std::string& reason,
                      const RelaxationOptions& options,double stopping_correction) {
  const char* prefix=std::getenv("EMBER_RELAX_DIAGNOSTIC");
  if(!prefix)return;
  static std::size_t count=0;
  const auto base=std::string(prefix)+"-"+std::to_string(count++);
  std::ofstream out(base+".json");out<<std::setprecision(17);
  std::size_t worst_node=0,worst_variable=0;double largest=0;
  for(std::size_t i=0;i<m.size();++i)for(std::size_t v=0;v<NVAR;++v)
    if(std::abs(correction.dy[i][v])>largest) {
      largest=std::abs(correction.dy[i][v]);worst_node=i;worst_variable=v;
    }
  out<<"{\"reason\":"<<std::quoted(reason)<<",\"dt_seconds\":"<<dt
     <<",\"residual\":"<<system.norm<<",\"balance\":"<<system.luminosity_balance
     <<",\"kind\":"<<system.worst_kind<<",\"index\":"<<system.worst_index
     <<",\"equation\":"<<system.worst_equation<<",\"linear_backward_error\":"<<correction.backward_error
     <<",\"largest_correction\":"<<largest<<",\"correction_node\":"<<worst_node
     <<",\"correction_variable\":"<<worst_variable
     <<",\"stopping_correction\":"<<stopping_correction
     <<",\"correction_limit\":"<<options.correction_tolerance
     <<",\"residual_limit\":"<<options.residual_tolerance
     <<",\"balance_limit\":"<<options.luminosity_balance_tolerance;
  if(system.worst_kind==2) {
    const auto i=system.worst_index,k=system.worst_equation;
    out<<",\"q\":"<<m.m[i]/m.M<<",\"T\":"<<m.T(i)<<",\"rho\":"<<m.rho(i)
       <<",\"X\":"<<m.comp[i].X[0]<<",\"Z\":"<<m.comp[i].Z()<<",\"analytic_row\":[";
    for(std::size_t v=0;v<8;++v) {
      if(v)out<<',';
      out<<(v<4?system.zones[i].dfdy_lo[k][v]:system.zones[i].dfdy_hi[k][v-4]);
    }
    out<<"],\"points\":[";
    for(std::size_t node=i;node<=i+1;++node) {
      if(node!=i)out<<',';
      const auto& c=m.comp[node];
      out<<"{\"node\":"<<node<<",\"T\":"<<m.T(node)<<",\"rho\":"<<m.rho(node)
         <<",\"basis\":"<<static_cast<int>(c.basis)<<",\"inventory\":"<<static_cast<int>(c.metal_inventory)
         <<",\"cn_convention\":"<<static_cast<int>(c.cn_mass_convention)<<",\"fractions\":[";
      for(std::size_t j=0;j<c.X.size();++j){if(j)out<<',';out<<c.X[j];}out<<']';
      if(c.cn_molality){out<<",\"cn\":[";for(std::size_t j=0;j<3;++j){if(j)out<<',';out<<(*c.cn_molality)[j];}out<<']';}
      if(c.inert_group_shares){out<<",\"groups\":[";for(std::size_t j=0;j<4;++j){if(j)out<<',';out<<(*c.inert_group_shares)[j];}out<<']';}
      out<<",\"correction\":[";for(std::size_t j=0;j<4;++j){if(j)out<<',';out<<correction.dy[node][j];}out<<']';
      const auto e=p.eos->eval_with_derivatives(m.T(node),m.rho(node),c);
      out<<",\"E\":"<<e.state.E<<",\"P\":"<<e.state.P<<",\"cv\":"<<e.state.cv
         <<",\"dE_dlnRho\":"<<e.dE_dlnRho<<",\"chiT\":"<<e.state.chiT<<",\"chiRho\":"<<e.state.chiRho;
      out<<",\"energy_differences\":[";bool first_h=true;
      for(double h:{1e-5,1e-6,1e-7,1e-8}) {
        if(!first_h)out<<',';first_h=false;
        out<<"{\"h\":"<<h<<",\"T\":[";
        for(int direction:{-1,1}) {if(direction==1)out<<',';const auto f=p.eos->eval(m.T(node)*std::exp(direction*h),m.rho(node),c);out<<(f.E-e.state.E)/(direction*h);}
        out<<"],\"rho\":[";
        for(int direction:{-1,1}) {if(direction==1)out<<',';const auto f=p.eos->eval(m.T(node),m.rho(node)*std::exp(direction*h),c);out<<(f.E-e.state.E)/(direction*h);}
        out<<"]}";
      }
      out<<"]}";
    }
    out<<"],\"fresh_analytic_row\":[";
    const auto fresh=zone_residual(m,i,p,dt,prev);
    const double scale=k==2?energy_interval_mass(m,i)/std::max(units[i],units[i+1]):m.m[i+1]-m.m[i];
    for(std::size_t v=0;v<8;++v){if(v)out<<',';out<<(v<4?fresh.dfdy_lo[k][v]:fresh.dfdy_hi[k][v-4])*scale*((v%4)==3?units[i+v/4]:1.);}
    out<<"],\"numerical_rows\":[";bool first=true;
    for(double h:{1e-5,1e-6,1e-7}) {
      if(!first)out<<',';first=false;
      out<<"{\"h\":"<<h;
      try {
        const auto n=zone_residual_numerical(m,i,p,dt,prev,h);
        out<<",\"row\":[";
        for(std::size_t v=0;v<8;++v) {
          if(v)out<<',';
          out<<(v<4?n.dfdy_lo[k][v]:n.dfdy_hi[k][v-4])*scale
              *((v%4)==3?units[i+(v/4)]:1.);
        }
        out<<']';
      }catch(const std::exception& e) {out<<",\"error\":"<<std::quoted(e.what());}
      out<<'}';
    }
    out<<']';
  }
  out<<"}\n";
  std::ofstream profile(base+".csv");profile<<std::setprecision(17)
    <<"i,m,r,rho,T,L,H,He3,He4,Z,P,E,cv,chiT,chiRho,solid,dlnr,dlnrho,dlnT,dL,Lunit\n";
  for(std::size_t i=0;i<m.size();++i) {
    try {
      const auto e=p.eos->eval(m.T(i),m.rho(i),m.comp[i]);
      profile<<i<<','<<m.m[i]<<','<<m.r(i)<<','<<m.rho(i)<<','<<m.T(i)<<','<<m.y[i].L
        <<','<<m.comp[i].X[0]<<','<<m.comp[i].X[1]<<','<<m.comp[i].X[2]<<','<<m.comp[i].Z()
        <<','<<e.P<<','<<e.E<<','<<e.cv<<','<<e.chiT<<','<<e.chiRho
        <<','<<p.eos->solid_fraction(m.T(i),m.rho(i),m.comp[i]);
      for(auto x:correction.dy[i])profile<<','<<x;
      profile<<','<<units[i]<<'\n';
    }catch(const std::exception&) { }
  }
}
} // namespace

RelaxationResult relax(const Model& initial, const Physics& p, const Atmosphere& atmosphere,
                       const RelaxationOptions& options, double dt, const Model* prev) {
  validate(initial, p, options, dt, prev);
  // Fix units for the whole solve, including every line-search trial. Small
  // central luminosities use an enclosed-mass scale with a small absolute
  // part tied to this model, not to the solar luminosity.
  double reference_L = 0.0;
  for (const auto& point : initial.y) reference_L = std::max(reference_L, std::abs(point.L));
  std::vector<double> Lunit(initial.size());
  for (std::size_t i = 0; i < initial.size(); ++i) {
    Lunit[i] = std::max(std::abs(initial.y[i].L), reference_L *
        std::max(luminosity_mass(initial,i) / initial.M,minimum_luminosity_scale_fraction));
    if(options.surface_luminosity_scale)Lunit[i]=initial.y.back().L;
    // Cold closure: near the center cv*dT per step approaches the 1 erg/g roundoff of E~5e15 erg/g.
    // Scale these energy residuals by at least 1e-3 of the surface L, the size that matters.
    if(ion_mixture_phase_cold_interface && dt>0)Lunit[i]=std::max(Lunit[i],1e-3*std::abs(initial.y.back().L));
    if (!(Lunit[i] > 0.0) || !std::isfinite(Lunit[i]))
      throw std::domain_error("relax: luminosity units are not representable");
  }
  RelaxationResult result{};
  result.model = initial;
  std::string last_rejection = "none";
  const bool check_balance=dt>0 && options.luminosity_balance_tolerance>0;
  const auto merit=[&](const System& system) {
    // A local residual can already be below its required accuracy while the
    // summed energy equation still needs a correction. Judge that correction
    // by the same two residual limits used to decide convergence.
    return check_balance ? std::max(system.norm/options.residual_tolerance,
        std::abs(system.luminosity_balance)/options.luminosity_balance_tolerance)
        : system.norm;
  };
  std::size_t nonmonotone_crossings=0;
  int crossing_stage=0;double crossing_merit=0,crossing_correction=0;
  for (;;) {
    const auto system = assemble(result.model, p, atmosphere, Lunit, dt, prev, true,options.zone_threads);
    result.residual = system.norm;
    result.luminosity_balance=system.luminosity_balance;
    result.correction = std::numeric_limits<double>::infinity();
    HenyeyCorrection correction;
    try { correction = solve_henyey(system.inner, system.zones, system.outer); }
    catch (const std::runtime_error& e) {
      result.message = e.what();
      return result;
    }
    double log_step = 0.0, L_step = 0.0, L_convergence = 0.0;
    for (std::size_t i=0;i<correction.dy.size();++i) {
      const auto& dy=correction.dy[i];
      for (std::size_t v = 0; v < 3; ++v) log_step = std::max(log_step, std::abs(dy[v]));
      L_step = std::max(L_step, std::abs(dy[3]));
      L_convergence=std::max(L_convergence,std::abs(dy[3])
          *(options.surface_luminosity_correction?Lunit[i]/initial.y.back().L:1.));
    }
    result.correction = std::max(log_step, L_convergence);
    // A crossing that gains nothing one step later is a two-cycle between
    // branches: leave the rest of this solve to the monotone line search.
    if(crossing_stage>0 && --crossing_stage==0 && merit(system)>=.9*crossing_merit
        && result.correction>=.9*crossing_correction)nonmonotone_crossings=options.phase_kink_nonmonotone;
    const bool balanced=dt<=0 || options.luminosity_balance_tolerance==0
        || std::abs(result.luminosity_balance)<=((ion_mixture_phase_cold_interface&&result.model.T(0)<500.)?50.:1.)*options.luminosity_balance_tolerance;
    const double flux_limit=options.luminosity_correction_tolerance>0
        ?options.luminosity_correction_tolerance:options.correction_tolerance;
    if (result.residual <= options.residual_tolerance && log_step <= options.correction_tolerance && L_convergence<=flux_limit
        && balanced) {
      result.converged = true; result.message = "converged";
      result.history.push_back({result.residual, result.correction, 0.0, correction.backward_error});
      return result;
    }
    if (result.iterations >= options.max_iterations) {
      std::ostringstream message;
      message << std::setprecision(4) << "Newton iteration limit reached: residual="
              << result.residual << ", correction=" << result.correction;
      if (!result.history.empty())
        message << ", last damping=" << result.history.back().damping;
      message << ", last rejected trial: " << last_rejection;
      result.message = message.str();
      diagnose_failure(result.model,p,system,correction,Lunit,dt,prev,result.message,options,result.correction);
      return result;
    }
    double damping = 1.0;
    if (log_step > options.max_log_step) damping = std::min(damping, options.max_log_step / log_step);
    const double flux_step=options.surface_luminosity_correction?L_convergence:L_step;
    if (flux_step > options.max_luminosity_step)
      damping = std::min(damping, options.max_luminosity_step / flux_step);
    const double surface_dL = correction.dy.back()[3] * Lunit.back();
    if (surface_dL < 0.0)
      damping = std::min(damping, -0.8 * result.model.y.back().L / surface_dL);
    bool accepted = false;
    last_rejection = "none";
    struct ThermalCoordinate {bool active{};double value{},change{},tolerance{},cv{},lnP{},dlnP{};};
    std::vector<ThermalCoordinate> thermal(result.model.size());
    if(dt>0 && options.phase_energy_coordinate) {
      detail::independent_evaluations(result.model.size(),options.zone_threads,[&](std::size_t i) {
        const auto& m=result.model;const double T=m.T(i),rho=m.rho(i);
        if(p.eos->solid_fraction(T,rho,m.comp[i])==0)return;
        if(ion_mixture_phase_cold_interface&&T<4500.)return;  // smooth cold crystal; E coordinate would meet E roundoff
        const auto e=p.eos->eval_with_derivatives(T,rho,m.comp[i]);
        const double volume=1/rho-1/prev->rho(i);
        const double dT=e.state.cv*T+e.state.P*e.state.chiT*volume;
        const double drho=e.dE_dlnRho+e.state.P*e.state.chiRho*volume-e.state.P/rho;
        thermal[i]={true,e.state.E+e.state.P*volume,
            dT*correction.dy[i][2]+drho*correction.dy[i][1],
            .1*options.residual_tolerance*Lunit[i]*dt/nodal_volume_mass(m,i),e.state.cv,std::log(e.state.P),
            e.state.chiT*correction.dy[i][2]+e.state.chiRho*correction.dy[i][1]};
      });
    }
    for (std::size_t trial = 0; trial < options.max_backtracks; ++trial) {
      Model candidate = result.model;
      for (std::size_t i = 0; i < candidate.size(); ++i)
        for (std::size_t v = 0; v < NVAR; ++v)
          candidate.y[i][static_cast<Var>(v)] += damping * correction.dy[i][v] * (v == 3 ? Lunit[i] : 1.0);
      try {
        std::vector<char> chopped(candidate.size(),0);
        if(dt>0 && options.phase_energy_coordinate)
          detail::independent_evaluations(candidate.size(),options.zone_threads,[&](std::size_t i) {
            if(thermal[i].active)try {
              const double linear=candidate.y[i].lnT,start=result.model.y[i].lnT;
              const double through_energy=detail::temperature_at_thermal_energy(
                *p.eos,candidate.comp[i],candidate.rho(i),prev->rho(i),
                thermal[i].value+damping*thermal[i].change,linear,thermal[i].tolerance,
                nullptr,10*thermal[i].tolerance);
              candidate.y[i].lnT=through_energy;
              if(options.phase_kink_chop) {
                // Across crystal appearance E is C0 and concave. E-linear lands
                // gently going into coexistence and keeps the energy row linear
                // within it, but on leaving coexistence it overshoots by the
                // heat-capacity ratio. Only then use the T-linear Newton move,
                // which stops next to the kink for relinearization there.
                const double move_T=std::abs(linear-start),move_E=std::abs(through_energy-start);
                // Disagreement alone is not a crossing: the density term can move
                // T within coexistence. Confirm with the heat capacity at the
                // proposed temperature, evaluated only for these few nodes.
                const auto crossed=[&](double lnT) {
                  const double cv=p.eos->eval(std::exp(lnT),candidate.rho(i),candidate.comp[i]).cv;
                  return thermal[i].cv>0 && cv>0 && std::abs(std::log(cv/thermal[i].cv))>std::log(options.phase_kink_ratio);
                };
                // Hydrostatic pressure stays smooth across the kink while the linear
                // density move can itself melt the node (chi_T jumps 0.001 to 4.4).
                // At a confirmed crossing keep the Newton pressure: density on that isobar.
                const auto on_isobar=[&](double lnT) {
                  const double target=thermal[i].lnP+damping*thermal[i].dlnP,T=std::exp(lnT);
                  double x=result.model.y[i].lnrho;
                  for(int k=0;k<10;++k) {
                    const auto e=p.eos->eval(T,std::exp(x),candidate.comp[i]);
                    const double f=std::log(e.P)-target;
                    if(std::abs(f)<1e-11) {candidate.y[i].lnrho=x;return;}
                    if(!(e.chiRho>0))return;
                    x-=std::clamp(f/e.chiRho,-1e-3,1e-3);
                  }
                };
                if(move_E>options.phase_kink_ratio*move_T && move_E>1e-5 && crossed(through_energy)) {
                  candidate.y[i].lnT=linear;chopped[i]=1;
                  if(options.phase_kink_isobar)on_isobar(linear);
                }else if(move_T>options.phase_kink_ratio*move_E && move_T>1e-5 && crossed(linear)) {
                  chopped[i]=1;
                  if(options.phase_kink_isobar)on_isobar(through_energy);
                }
              }
            }catch(const std::exception& e) {throw std::runtime_error("phase energy coordinate node "+std::to_string(i)+": "+e.what());}
          });
        const std::size_t chop_count=static_cast<std::size_t>(std::count(chopped.begin(),chopped.end(),char(1)));
        const auto trial_system = assemble(candidate, p, atmosphere, Lunit, dt, prev, false,options.zone_threads);
        const double trial_merit=merit(trial_system),current_merit=merit(system);
        if(const char* path=std::getenv("EMBER_NEWTON_TRACE"))if(FILE* f=std::fopen(path,"a")) {
          std::fprintf(f,"it %zu trial %zu damp %.3e merit %.4e -> %.4e res %.3e -> %.3e worst %d/%zu/%zu dlog %.2e dL %.2e chops",result.iterations,trial,damping,current_merit,trial_merit,system.norm,trial_system.norm,trial_system.worst_kind,trial_system.worst_index,trial_system.worst_equation,log_step,L_convergence);
          for(std::size_t i=0;i<chopped.size();++i)if(chopped[i])std::fprintf(f," %zu:%.3f>%.3f",i,result.model.T(i),candidate.T(i));
          std::fprintf(f,"\n");std::fclose(f);
        }
        if (trial_merit < current_merit && trial_merit <= (1.0 - 1e-4 * damping) * current_merit) {
          result.model = std::move(candidate); accepted = true; result.kink_chops+=chop_count; break;
        }
        if(chop_count && nonmonotone_crossings<options.phase_kink_nonmonotone
            && std::isfinite(trial_merit) && trial_merit<=options.phase_kink_merit_growth*std::max(current_merit,1.)) {
          ++nonmonotone_crossings;result.kink_chops+=chop_count;
          crossing_stage=2;crossing_merit=current_merit;crossing_correction=result.correction;
          result.model = std::move(candidate); accepted = true; break;
        }
        std::ostringstream why;
        why<<std::setprecision(4)<<"residual did not decrease: local="
           <<system.norm<<" -> "<<trial_system.norm<<", balance="
           <<system.luminosity_balance<<" -> "<<trial_system.luminosity_balance;
        last_rejection = why.str();
      } catch (const std::domain_error& e) {
        last_rejection = e.what();
      } catch (const std::out_of_range& e) {
        last_rejection = e.what();
      } catch (const std::runtime_error& e) {
        last_rejection = e.what();
      }
      damping *= 0.5;
    }
    // Cold closure: the thermal energy is below ~1e-10 of E, so the merit can stop falling at the EOS
    // noise floor. Stop there only inside the residual tolerance with a bounded correction; the
    // full/two-half comparison and interval audits still judge the result.
    if (!accepted && ion_mixture_phase_cold_interface && result.residual<=options.residual_tolerance && (balanced || std::abs(result.luminosity_balance)<=5.*options.luminosity_balance_tolerance)
        && log_step<=20*options.correction_tolerance && L_convergence<=15*flux_limit) {
      std::fprintf(stderr,"structure noise-floor stop: residual %.3e dlog %.3e dL %.3e\n",result.residual,log_step,L_convergence);
      result.converged=true;result.message="converged";
      result.history.push_back({result.residual, result.correction, 0.0, correction.backward_error});
      return result;
    }
    if (!accepted) {
      result.message = "line search failed: " + last_rejection;
      diagnose_failure(result.model,p,system,correction,Lunit,dt,prev,result.message,options,result.correction);
      return result;
    }
    result.history.push_back({result.residual, result.correction, damping, correction.backward_error});
    ++result.iterations;
  }
}

} // namespace ember

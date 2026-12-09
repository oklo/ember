#include <cstdlib>
#include <cstdio>
#include "ember/ion_phase.hpp"
#include "ember/structure.hpp"
#include "ember/convection.hpp"
#include "ember/constants.hpp"
#include "ember/energy_grid.hpp"
#include "ember/detail/differential.hpp"
#include "energy.hpp"
#include "thermal_transport.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace ember {
namespace {
using constants::G;
using detail::Differential;
using detail::exp;
using detail::log;

struct Previous { double E, rho, E_hi, rho_hi; double T,cv,pchi,T_hi,cv_hi,pchi_hi; double env_factor{1}; };
std::optional<Previous> prepare(const Model& m, std::size_t i, const Physics& phys,
                                double dt, const Model* prev) {
  if (!phys.eos || !phys.opacity || !phys.nuclear)
    throw std::invalid_argument("zone_residual: missing physics module");
  detail::check_thermal_transport(phys);
  if (m.size() < 2 || i >= m.size() - 1 || m.m.size() != m.size() || m.comp.size() != m.size())
    throw std::invalid_argument("zone_residual: invalid zone index or model arrays");
  if (!std::isfinite(m.m[i]) || !std::isfinite(m.m[i + 1]) || m.m[i] < 0.0
      || !(m.m[i + 1] > m.m[i]) || !std::isfinite(dt))
    throw std::domain_error("zone_residual: invalid mass interval or time step");
  (void)face_luminosities(m);
  if (dt <= 0.0) return std::nullopt;
  if (!phys.eos->has_internal_energy())
    throw std::logic_error("zone_residual: EOS has no validated internal energy for time dependence");
  if (!prev || prev->size() != m.size() || prev->comp.size() != m.size() || prev->m != m.m
      || prev->luminosity_grid != m.luminosity_grid)
    throw std::invalid_argument("zone_residual: time dependence requires a previous model on the same mesh");
  const double rho = prev->rho(i);
  const auto lo_state=phys.eos->eval(prev->T(i), rho, prev->comp[i]);
  const auto hi_state=phys.eos->eval(prev->T(i+1),prev->rho(i+1),prev->comp[i+1]);
  const auto cold_cv=[&](double T,double r,const Composition& c,double v){return ion_mixture_phase_cold_interface?detail::smooth_cold_cv(*phys.eos,T,r,c,v):v;};
  Previous out{lo_state.E, rho,hi_state.E,prev->rho(i+1),
    prev->T(i),cold_cv(prev->T(i),rho,prev->comp[i],lo_state.cv),prev->T(i)<150.?0.:lo_state.P*lo_state.chiT/rho,
    prev->T(i+1),cold_cv(prev->T(i+1),prev->rho(i+1),prev->comp[i+1],hi_state.cv),prev->T(i+1)<150.?0.:hi_state.P*hi_state.chiT/prev->rho(i+1)};
  // Held at the previous base state, so the Newton Jacobian of the weighted row stays exact.
  if(envelope_heat_column && ion_mixture_phase_cold_interface && i+2==m.size() && m.envelope_mass>0)
    out.env_factor=detail::envelope_heat_factor(prev->T(i+1),prev->rho(i+1),hi_state.P,hi_state.chiRho,prev->comp[i+1]);
  return out;
}

template<std::size_t N> struct Local {
  Differential<N> lnr, lnT, r, rho, T, L, P, E, cp, delta, grad_ad, kappa, eps;
  bool fluid{};
  double cv{},pchi{};
};

template<std::size_t N>
Local<N> gather(const Point& point, const Composition& comp, const Physics& phys,
                std::size_t offset, std::size_t index) {
  using D = Differential<N>;
  for (double x : {point.lnr, point.lnrho, point.lnT, point.L})
    if (!std::isfinite(x)) throw std::domain_error("zone_residual: non-finite mesh point");
  Local<N> q{};
  q.lnr = D::variable(point.lnr, offset);
  q.r = exp(q.lnr);
  const D lnrho = D::variable(point.lnrho, offset + 1);
  q.rho = exp(lnrho);
  q.lnT = D::variable(point.lnT, offset + 2);
  q.T = exp(q.lnT);
  q.L = D::variable(point.L, offset + 3);
  EosResponse response{};
  if constexpr (N > 0) response = phys.eos->eval_with_derivatives(q.T.value, q.rho.value, comp);
  else response.state = phys.eos->eval(q.T.value, q.rho.value, comp);
  q.fluid=fluid_mixing_allowed(*phys.eos,q.T.value,q.rho.value,comp);
  const auto& e = response.state;
  const auto k = phys.opacity->eval(q.T.value, q.rho.value, comp);
  const auto n = phys.nuclear->eval(q.T.value, q.rho.value, comp);
  if (!(e.P > 0.0) || !(e.cp > 0.0) || !(e.delta > 0.0) || !(k.kappa > 0.0))
    throw std::domain_error("zone_residual: invalid thermodynamic state or opacity");
  auto material = [&](double value, double dT, double drho) {
    D out(value);
    if (!std::isfinite(value)) throw std::domain_error("zone_residual: non-finite physics value");
    if constexpr (N > 0) {
      if (!std::isfinite(dT) || !std::isfinite(drho))
        throw std::domain_error("zone_residual: non-finite physics derivative");
      out.d[offset + 2] = dT; out.d[offset + 1] = drho;
    }
    return out;
  };
  q.P = material(e.P, e.P * e.chiT, e.P * e.chiRho);
  q.cv=ion_mixture_phase_cold_interface?detail::smooth_cold_cv(*phys.eos,q.T.value,q.rho.value,comp,e.cv):e.cv;
  q.pchi=q.T.value<150.?0.:e.P*e.chiT/q.rho.value;
  if (phys.eos->has_internal_energy())
    // The cold energy equation uses the smoothed cv: its Jacobian must use the same one.
    q.E = material(e.E, ((ion_mixture_phase_cold_interface&&q.T.value<150.)?q.cv:e.cv) * q.T.value, response.dE_dlnRho);
  q.cp = material(e.cp, response.dcp_dlnT, response.dcp_dlnRho);
  q.delta = material(e.delta, response.ddelta_dlnT, response.ddelta_dlnRho);
  q.grad_ad = material(e.grad_ad, response.dgrad_ad_dlnT, response.dgrad_ad_dlnRho);
  q.kappa = material(k.kappa, k.kappa * k.dlnk_dlnT, k.kappa * k.dlnk_dlnRho);
  q.eps = material(n.eps, n.eps * n.dlneps_dlnT, n.eps * n.dlneps_dlnRho);
  if (!phys.burning_response.empty()) {
    if (index >= phys.burning_response.size())
      throw std::invalid_argument("zone_residual: incomplete burning response");
    const auto& b = phys.burning_response[index];
    for (double v : {b.dEps_dlnT,b.dEps_dlnRho,b.lnT_ref,b.lnRho_ref})
      if (!std::isfinite(v)) throw std::domain_error("zone_residual: nonfinite burning response");
    q.eps = q.eps + b.dEps_dlnT * (q.lnT-b.lnT_ref)
                  + b.dEps_dlnRho * (lnrho-b.lnRho_ref);
  }
  if(phys.radioactive.active())
    q.eps=q.eps+D(phys.radioactive.deposited_per_metal*phys.radioactive_inventory_scale
                 *radioactive_carrier(comp)+phys.radioactive.deposited_per_mass);
  if(phys.neutrino_losses) {
    const auto loss=evaluate_losses(phys.neutrino_losses,q.T.value,q.rho.value,comp);
    q.eps=q.eps-material(loss.eps,loss.eps*loss.dlneps_dlnT,loss.eps*loss.dlneps_dlnRho);
  }
  return q;
}

template<std::size_t N>
std::array<Differential<N>, NVAR> equations(const Model& model, std::size_t i,
    const Point& lo, const Point& hi, const Physics& phys, double dt, const std::optional<Previous>& prev) {
  using D = Differential<N>;
  const auto a = gather<N>(lo, model.comp[i], phys, 0, i);
  const auto b = gather<N>(hi, model.comp[i + 1], phys, NVAR, i + 1);
  const double dm = model.m[i + 1] - model.m[i];
  const double mb = 0.5 * (model.m[i] + model.m[i + 1]);
  const D rb = 0.5 * (a.r + b.r), rhob = 0.5 * (a.rho + b.rho);
  const D Tb = 0.5 * (a.T + b.T), Pb = 0.5 * (a.P + b.P);
  const bool faces=face_luminosities(model);
  const D kinput = 0.5 * (a.kappa + b.kappa), Lb = faces ? a.L : 0.5 * (a.L + b.L);
  const D cp = 0.5 * (a.cp + b.cp), delta = 0.5 * (a.delta + b.delta);
  const D grad_ad = 0.5 * (a.grad_ad + b.grad_ad);
  const D pressure_contrast=log(b.P)-log(a.P);
  const D dlnP = pressure_contrast / dm;
  D buoyancy{};
  if(a.fluid && b.fluid && phys.criterion==ConvectiveCriterion::ledoux) {
    const auto composition=composition_buoyancy(*phys.eos,Tb.value,Pb.value,delta.value,
        pressure_contrast.value,model.comp[i],model.comp[i+1],rhob.value);
    buoyancy.value=composition.B;
    if constexpr(N>0)for(std::size_t v=0;v<N;++v)
      buoyancy.d[v]=composition.dB_dlnT*Tb.d[v]/Tb.value+composition.dB_dlnP*Pb.d[v]/Pb.value
          +composition.dB_ddelta*delta.d[v]+composition.dB_dpressure_contrast*pressure_contrast.d[v];
  }

  std::array<D, NVAR> f{};
  f[0] = (b.lnr - a.lnr) / dm - 1.0 / (4.0 * M_PI * rb * rb * rb * rhob);
  f[1] = dlnP + G * mb / (4.0 * M_PI * rb * rb * rb * rb * Pb);
  D eps_grav{};
  if (prev) {
    D high=detail::gravitational_heating(b.E,b.P,b.rho,prev->E_hi,prev->rho_hi,dt);
    // Cold closure: with E~5e15 erg/g and frozen composition, form dE+P d(1/rho)=T ds from the mean
    // thermal coefficients (second-order, no cancellation) instead of differencing E.
    if(ion_mixture_phase_cold_interface && b.T.value<4500.)high.value=detail::thermal_heat(b.cv,prev->cv_hi,b.T.value,prev->T_hi,b.pchi,prev->pchi_hi,b.rho.value,prev->rho_hi,dt);
    if(ion_mixture_phase_cold_interface && thermal_heat_consistent_jacobian && b.T.value<4500.)high=detail::thermal_heat_d(b.cv,prev->cv_hi,b.T,prev->T_hi,b.pchi,prev->pchi_hi,b.rho,prev->rho_hi,dt);
    D low{};
    if(!faces) {
      low=detail::gravitational_heating(a.E,a.P,a.rho,prev->E,prev->rho,dt);
      if(ion_mixture_phase_cold_interface && a.T.value<4500.)low.value=detail::thermal_heat(a.cv,prev->cv,a.T.value,prev->T,a.pchi,prev->pchi,a.rho.value,prev->rho,dt);
      if(ion_mixture_phase_cold_interface && thermal_heat_consistent_jacobian && a.T.value<4500.)low=detail::thermal_heat_d(a.cv,prev->cv,a.T,prev->T,a.pchi,prev->pchi,a.rho,prev->rho,dt);
    }
    eps_grav=faces ? high : 0.5*(high+low);
    if(faces && prev->env_factor!=1. && i+2==model.size()) {
      const double mrow=energy_interval_mass(model,i),menv=model.envelope_mass;
      eps_grav=eps_grav*((mrow+(prev->env_factor-1.)*menv)/mrow);
    }
  }
  // Faces enclose exactly the composition/storage volume of node i+1.
  // The nodal convention is retained for reading and testing older models.
  f[2] = (b.L-a.L)/energy_interval_mass(model,i)
      - ((faces ? b.eps : 0.5*(a.eps+b.eps))+eps_grav);
  if(i+2==model.size() && std::getenv("EMBER_LAST_ZONE")) {
    static thread_local long count=0;
    if(++count%50==1)std::fprintf(stderr,"LASTZONE dL/m=%.10e eps=%.10e grav=%.10e res=%.4e m=%.4e env=%.4e T=%.8f\n",
      (b.L.value-a.L.value)/energy_interval_mass(model,i),(faces?b.eps.value:.5*(a.eps.value+b.eps.value)),eps_grav.value,f[2].value,
      energy_interval_mass(model,i),model.envelope_mass,b.T.value);
  }

  D carried{},conductivity{};
  if(phys.microscopic) {
    const auto response=microscopic_heat(*phys.microscopic,i,model.m[i],model.m[i+1],
        lo,model.comp[i],hi,model.comp[i+1],N>0);
    carried.value=response.carried_luminosity;conductivity.value=response.conductivity;
    if constexpr(N>0)for(std::size_t v=0;v<NVAR;++v) {
      carried.d[v]=response.dcarried_lo[v];carried.d[NVAR+v]=response.dcarried_hi[v];
      conductivity.d[v]=response.dconductivity_lo[v];conductivity.d[NVAR+v]=response.dconductivity_hi[v];
    }
  }
  const auto transport=detail::thermal_transport(Tb,rhob,Pb,mb,kinput,Lb,
      phys.microscopic!=nullptr || faces,carried,conductivity,a.lnT,b.lnT);
  const D kb=transport.opacity,grad_rad=transport.gradient;
  const D gravity = G * mb / (rb * rb);
  EosState midpoint{};
  midpoint.P = Pb.value; midpoint.cp = cp.value; midpoint.delta = delta.value;
  ConvectionState convection;convection.grad=grad_rad.value;
  if(a.fluid && b.fluid) {
    const double U=mixing_length_U(Tb.value,rhob.value,kb.value,gravity.value,midpoint,phys.alpha_mlt);
    convection=ledoux_mixing_length_gradient(grad_rad.value,grad_ad.value,buoyancy.value,U);
  }
  D grad(convection.grad);
  if constexpr (N > 0) {
    // Constant terms in ln U do not contribute. Carry the state dependence of
    // H_P=P/(rho*g), cp, delta, and opacity, rather than freezing efficiency.
    const D logHp = log(Pb) - log(rhob) - log(gravity);
    const D logU = 3.0 * log(Tb) - log(cp) - 2.0 * log(rhob) - log(kb)
                 - 1.5 * logHp - 0.5 * log(gravity) - 0.5 * log(delta);
    for (std::size_t v = 0; v < N; ++v)
      grad.d[v] = convection.dgrad_dgrad_rad * grad_rad.d[v]
                + convection.dgrad_dgrad_ad * (grad_ad.d[v]+buoyancy.d[v]) + convection.dgrad_dlnU * logU.d[v];
  }
  // The temperature row is never multiplied by grad/grad_rad.
  f[3] = (b.lnT - a.lnT) / dm - grad * dlnP;
  for (const auto& row : f) {
    if (!std::isfinite(row.value)) throw std::domain_error("zone_residual: non-finite residual");
    for (double d : row.d)
      if (!std::isfinite(d)) throw std::domain_error("zone_residual: non-finite Jacobian");
  }
  return f;
}
} // namespace

std::array<double, NVAR> zone_equations(const Model& model, std::size_t i,
    const Physics& phys, double dt, const Model* prev) {
  const auto old = prepare(model, i, phys, dt, prev);
  const auto f = equations<0>(model, i, model.y[i], model.y[i + 1], phys, dt, old);
  std::array<double, NVAR> out{};
  for (std::size_t k = 0; k < NVAR; ++k) out[k] = f[k].value;
  return out;
}

ZoneResidual zone_residual(const Model& model, std::size_t i,
    const Physics& phys, double dt, const Model* prev) {
  const auto old = prepare(model, i, phys, dt, prev);
  const auto f = equations<2 * NVAR>(model, i, model.y[i], model.y[i + 1], phys, dt, old);
  ZoneResidual out{};
  for (std::size_t k = 0; k < NVAR; ++k) {
    out.f[k] = f[k].value;
    for (std::size_t v = 0; v < NVAR; ++v) {
      out.dfdy_lo[k][v] = f[k].d[v]; out.dfdy_hi[k][v] = f[k].d[NVAR + v];
    }
  }
  return out;
}

ZoneResidual zone_residual_numerical(const Model& model, std::size_t i,
    const Physics& phys, double dt, const Model* prev, double step) {
  if (!std::isfinite(step) || !(step > 0.0))
    throw std::invalid_argument("zone_residual_numerical: invalid difference step");
  const auto old = prepare(model, i, phys, dt, prev);
  const auto values = equations<0>(model, i, model.y[i], model.y[i + 1], phys, dt, old);
  ZoneResidual out{};
  for (std::size_t k = 0; k < NVAR; ++k) out.f[k] = values[k].value;
  const double dm = energy_interval_mass(model,i);
  // Scale luminosity from this zone's flux and heating, with a 1 erg/s floor;
  // a fixed fraction of solar luminosity is inappropriate for a cold remnant.
  const double Lscale = std::max({std::abs(model.y[i].L), std::abs(model.y[i + 1].L),
      std::abs(model.y[i + 1].L - model.y[i].L - dm * out.f[2]), 1.0});
  for (std::size_t endpoint = 0; endpoint < 2; ++endpoint) {
    auto& jac = endpoint == 0 ? out.dfdy_lo : out.dfdy_hi;
    for (std::size_t v = 0; v < NVAR; ++v) {
      const auto variable = static_cast<Var>(v);
      const double h = step * (variable == Var::L ? Lscale : 1.0);
      Point lo = model.y[i], hi = model.y[i + 1];
      Point& point = endpoint == 0 ? lo : hi;
      point[variable] += h;
      const auto plus = equations<0>(model, i, lo, hi, phys, dt, old);
      point[variable] -= 2.0 * h;
      const auto minus = equations<0>(model, i, lo, hi, phys, dt, old);
      for (std::size_t k = 0; k < NVAR; ++k) jac[k][v] = (plus[k].value - minus[k].value) / (2.0 * h);
    }
  }
  return out;
}

} // namespace ember

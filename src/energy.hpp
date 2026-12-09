#pragma once
#include <algorithm>
#include <cmath>

namespace ember::detail {

// Shared backward gravitational heating convention. Scalar
// may be double or a chain-rule value; the previous state is held fixed.
template<class Scalar>
Scalar gravitational_heating(const Scalar& E, const Scalar& P, const Scalar& rho,
                             double previous_E, double previous_rho, double dt) {
  return -(E - previous_E + P * (1.0 / rho - 1.0 / previous_rho)) / dt;
}

// Below 150 K the tabulated cv is a small remainder of large cancelling terms, noisy by ~10% in the core. Form it
// directly: degenerate electrons (Sommerfeld, relativistic) plus Debye ions with theta=0.45 T_p per species.
// Checked against the EOS: node at rho=14539 He gives 18.5 vs 18.03 erg/g/K at 10 K; rho=27.5 H 1500 vs 1390.
template<class EosT,class C>
double smooth_cold_cv(const EosT&,double T,double rho,const C& c,double cv) {
  if(T>=150.)return cv;
  constexpr double k=1.380649e-16,mc2=8.18710565e-7,lambda=3.8615927e-11,amu=1.66053907e-24,R=8.31446e7;
  const double Z=c.Z(),x_h=c.X[0],x_3=c.X[1],x_4=c.X[2];
  const double Ye=x_h+2./3*x_3+.5*x_4+.5*Z;
  const double n=rho*Ye/amu,x=lambda*std::cbrt(3*M_PI*M_PI*n);
  const double electrons=M_PI*M_PI*k*(k*T/mc2)*std::sqrt(1+x*x)/(x*x)*n/rho;
  const auto debye=[&](double share,double A,double charge) {
    if(!(share>0))return 0.;
    const double tp=7.83e6*(charge/A)*std::sqrt(rho/1e6),u=T/(.45*tp);
    return 233.8*R*share/A*u*u*u;
  };
  return electrons+debye(x_h,1.,1.)+debye(x_3,3.,2.)+debye(x_4,4.,2.)+debye(Z,16.,8.);
}
// -(dE+P d(1/rho))/dt = -T ds/dt from mean coefficients at the two states: cv dT - (P chi_T/rho) d ln rho.
inline double thermal_heat(double cv,double cv0,double T,double T0,double pchi,double pchi0,double rho,double rho0,double dt) {
  return -(.5*(cv+cv0)*(T-T0)-.5*(pchi+pchi0)*std::log(rho/rho0))/dt;
}

// Same form with T and rho carrying derivatives: d/dlnT=-cvbar T/dt, d/dlnrho=+pchibar/dt (coefficients held), which
// is the exact Jacobian of the residual up to dcv/dT (T-T0)/2, instead of the EOS dE/dlnrho - P/rho cancellation.
template<class D>
D thermal_heat_d(double cv,double cv0,const D& T,double T0,double pchi,double pchi0,const D& rho,double rho0,double dt) {
  return -((.5*(cv+cv0))*(T-T0)-(.5*(pchi+pchi0))*log(rho*(1./rho0)))*(1./dt);
}

// Envelope reservoir heat capacity relative to lumping its mass at the base state: f = int cv dm/(M_env cv_b).
// Thin isothermal column, m ~ P, rho = rho_b (P/P_b)^(1/chi_rho), metallic part P>3e12 (the molecular layer holds a
// fraction 3e12/P_b ~ 2e-3 of the mass and is omitted). cv: Sommerfeld electrons harmonically capped by 3/2 k n_e/rho,
// Debye ions capped by 3R/A. Matches quadrature along native envelope profiles to 0.5% at 10.7-133 K
// (surface/envelope_column.py, surface/envelope_column.log). Cold closure only: returns 1 at T>=150 K.
template<class C>
double envelope_heat_factor(double T,double rho,double P,double chiRho,const C& c) {
  if(!(T<150.) || !(P>3e12) || !(chiRho>1) || !(rho>0))return 1.;
  constexpr double k=1.380649e-16,mc2=8.18710565e-7,lambda=3.8615927e-11,amu=1.66053907e-24,R=8.31446e7;
  const double Z=c.Z(),x_h=c.X[0],x_3=c.X[1],x_4=c.X[2];
  const double Ye=x_h+2./3*x_3+.5*x_4+.5*Z;
  const auto cv=[&](double r) {
    const double n=r*Ye/amu,x=lambda*std::cbrt(3*M_PI*M_PI*n);
    const double e=M_PI*M_PI*k*(k*T/mc2)*std::sqrt(1+x*x)/(x*x)*n/r;
    double out=1./(1./e+1./(1.5*k*n/r));
    const auto debye=[&](double share,double A,double charge) {
      if(!(share>0))return 0.;
      const double tp=7.83e6*(charge/A)*std::sqrt(r/1e6),u=T/(.45*tp),d=233.8*R*share/A*u*u*u;
      return 1./(1./d+A/(3*R*share));
    };
    return out+debye(x_h,1.,1.)+debye(x_3,3.,2.)+debye(x_4,4.,2.)+debye(Z,16.,8.);
  };
  const double s0=3e12/P;constexpr int N=64;double sum=0;
  for(int j=0;j<N;++j) {
    const double t=(j+.5)/N,s=s0+(1-s0)*t*t*t;
    sum+=cv(rho*std::pow(s,1./chiRho))*3*t*t*(1-s0)/N;
  }
  return sum/cv(rho);
}

} // namespace ember::detail

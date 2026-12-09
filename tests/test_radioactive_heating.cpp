#include "ember/radioactive_heating.hpp"
#include "ember/structure.hpp"
#include "ember/constants.hpp"
#include "ember/nuclear_cn.hpp"
#include "ember/energy_grid.hpp"
#include "ember/evolution.hpp"
#include "ember/boundary.hpp"
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

using namespace ember;
namespace {
int checks=0;
void require(bool ok,const char* message){++checks;if(!ok)throw std::runtime_error(message);}
constexpr double year=31557600.;
std::size_t index(const RadioactiveHeating& h,const char* name) {
  for(std::size_t k=0;k<h.nuclides().size();++k)if(h.nuclides()[k].name==name)return k;
  throw std::logic_error("missing nuclide");
}
// Direct integration of the 152Gd -> 148Sm -> 144Nd and 190Pt -> 186Os chains
// by RK4, as an independent check of the decay-chain propagation.
void bateman_against_integration() {
  const RadioactiveHeating h;
  const std::size_t gd=index(h,"Gd152"),sm=index(h,"Sm148"),nd=index(h,"Nd144"),pt=index(h,"Pt190"),os=index(h,"Os186");
  double y[5]={h.initial_per_metal(gd),h.initial_per_metal(sm),h.initial_per_metal(nd),h.initial_per_metal(pt),h.initial_per_metal(os)};
  const double l[5]={h.decay_constant(gd),h.decay_constant(sm),h.decay_constant(nd),h.decay_constant(pt),h.decay_constant(os)};
  auto f=[&](const double* n,double* d){
    d[0]=-l[0]*n[0];d[1]=l[0]*n[0]-l[1]*n[1];d[2]=l[1]*n[1]-l[2]*n[2];d[3]=-l[3]*n[3];d[4]=l[3]*n[3]-l[4]*n[4];};
  double t=0;const double t_end=1e16*year;const std::size_t steps=200000;
  // Uniform steps resolve the shortest lifetime (190Pt, 4.8e11 yr) and the chain to 3e16 yr.
  const double dt=t_end/steps;
  for(std::size_t s=0;s<steps;++s) {
    double k1[5],k2[5],k3[5],k4[5],tmp[5];
    f(y,k1);for(int i=0;i<5;++i)tmp[i]=y[i]+.5*dt*k1[i];
    f(tmp,k2);for(int i=0;i<5;++i)tmp[i]=y[i]+.5*dt*k2[i];
    f(tmp,k3);for(int i=0;i<5;++i)tmp[i]=y[i]+dt*k3[i];
    f(tmp,k4);for(int i=0;i<5;++i)y[i]+=dt/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
    t+=dt;
  }
  const std::size_t ids[5]={gd,sm,nd,pt,os};
  for(int i=0;i<5;++i) {
    const double exact=h.number_per_metal(ids[i],t);
    const double scale=std::max(std::abs(exact),1e-30*h.initial_per_metal(ids[i]));
    require(std::abs(exact-y[i])<=1e-6*scale+1e-9*h.initial_per_metal(ids[i]),"Bateman solution differs from direct integration");
  }
}
void chain_conservation() {
  const RadioactiveHeating h;
  const std::size_t gd=index(h,"Gd152"),sm=index(h,"Sm148"),nd=index(h,"Nd144");
  const double initial=h.initial_per_metal(gd)+h.initial_per_metal(sm)+h.initial_per_metal(nd);
  for(double age:{1e12,3.9e12,1e14,1e16,1e18}) {
    const double t=age*year;
    const double total=h.number_per_metal(gd,t)+h.number_per_metal(sm,t)+h.number_per_metal(nd,t)+h.decays_per_metal(nd,t);
    require(std::abs(total-initial)<=1e-12*initial,"alpha chain does not conserve nuclei");
  }
}
// The released-energy ledger must equal the time integral of deposited plus
// neutrino power; Simpson's rule in ln t over each interval.
void ledger() {
  const RadioactiveHeating h;
  for(auto [a,b]:{std::pair{3.9e12,4.0e12},std::pair{1e14,1e15},std::pair{1e18,1e20},std::pair{1e20,1e22}}) {
    const double t0=a*year,t1=b*year;const std::size_t n=2000;
    double integral=0;const double u0=std::log(t0),du=(std::log(t1)-u0)/n;
    for(std::size_t i=0;i<=n;++i) {
      const double t=std::exp(u0+du*static_cast<double>(i));const auto r=h.rates(t);
      const double w=(i==0||i==n)?1:(i%2?4:2);
      integral+=w*(r.deposited_per_metal+r.neutrino_per_metal)*t;
    }
    integral*=du/3;
    const double expected=h.released_per_metal(t0,t1);
    require(std::abs(integral-expected)<=1e-7*expected,"energy ledger differs from integrated power");
  }
}
void options_and_proton_decay() {
  require(RadioactiveHeating().rates(0).deposited_per_mass==0,"baryon decay must be off by default");
  RadioactiveOptions o;o.proton_lifetime_years=1e35;o.proton_deposited_fraction=.8;
  const auto r=RadioactiveHeating(o).rates(1e20*year);
  const double total=constants::c*constants::c/(1e35*year);
  require(std::abs(r.deposited_per_mass-.8*total)<=1e-15*total && std::abs(r.neutrino_per_mass-.2*total)<=1e-15*total,
      "baryon decay split differs");
  RadioactiveOptions slow;slow.electron_capture_rate_factor=.5;
  const RadioactiveHeating base,half(slow);const auto v=index(base,"V50");
  require(std::abs(half.decay_constant(v)-.5*base.decay_constant(v))<=1e-15*base.decay_constant(v),"EC factor not applied");
  require(half.decay_constant(index(base,"Ca48"))==base.decay_constant(index(base,"Ca48")),"EC factor applied to a non-EC nuclide");
  bool threw=false;try{RadioactiveOptions bad;bad.electron_capture_rate_factor=0;RadioactiveHeating x(bad);}catch(const std::invalid_argument&){threw=true;}
  require(threw,"invalid options accepted");
  threw=false;try{(void)RadioactiveHeating(o).rates(1e34*year);}catch(const std::domain_error&){threw=true;}
  require(threw,"heating-only proton decay accepted after significant mass loss");
}
void interval_energy() {
  const RadioactiveHeating h;
  for(auto [age,duration]:{std::pair{0.,1e12},std::pair{3.9e12,2e14},
                         std::pair{1e16,3e16},std::pair{1e19,4e19},std::pair{1e23,2e24}}) {
    const double t=age*year,dt=duration*year;
    const auto energy=h.interval_energy(t,dt),a=h.interval_energy(t,dt*.37),b=h.interval_energy(t+dt*.37,dt*.63);
    const auto mean=h.average_rates(t,dt);
    require(std::abs(energy.deposited_per_metal-a.deposited_per_metal-b.deposited_per_metal)<2e-11*energy.deposited_per_metal,
            "deposited energy changes when an interval is subdivided");
    require(std::abs(energy.neutrino_per_metal-a.neutrino_per_metal-b.neutrino_per_metal)<2e-11*energy.neutrino_per_metal,
            "neutrino energy changes when an interval is subdivided");
    require(std::abs(mean.deposited_per_metal*dt/energy.deposited_per_metal-1)<1e-14,
            "mean heating does not reproduce the interval energy");
    // Independent quadrature of instantaneous powers, separately by channel.
    double deposited=0,neutrino=0;constexpr unsigned n=4000;
    for(unsigned i=0;i<=n;++i) {
      const auto r=h.rates(t+dt*static_cast<double>(i)/n);
      const double weight=i==0||i==n?1:i%2?4:2;
      deposited+=weight*r.deposited_per_metal;neutrino+=weight*r.neutrino_per_metal;
    }
    deposited*=dt/(3*n);neutrino*=dt/(3*n);
    require(std::abs(deposited/energy.deposited_per_metal-1)<2e-7,"finite-interval deposited energy fails independent quadrature");
    require(std::abs(neutrino/energy.neutrino_per_metal-1)<2e-7,"finite-interval neutrino energy fails independent quadrature");
  }
  for(double age:{0.,1e14,1e17,1e24}) {
    // At large ages, t+dt rounds to t: a difference of cumulative decays fails.
    const double t=age*year,dt=1e-3;const auto e=h.interval_energy(t,dt);const auto r=h.rates(t);
    require(std::abs(e.deposited_per_metal/dt/r.deposited_per_metal-1)<1e-12,"short-interval heating lost to cancellation");
    require(std::abs(e.neutrino_per_metal/dt/r.neutrino_per_metal-1)<1e-12,"short-interval neutrinos lost to cancellation");
  }
}
void conserved_inventory() {
  auto initial=solar_scaled(.7,.02);initial.basis=AbundanceBasis::baryon_mass;
  initial.metal_inventory=MetalInventory::gs98;initial.cn_molality=initial_gs98_cn(initial);
  initial=explicit_cn_material(initial);
  auto burned=initial;auto& cn=*burned.cn_molality;
  const double captures=.25*cn[0];cn[0]-=captures;cn[2]+=captures;
  burned[Species::H1]-=2*captures;
  for(std::size_t k=METAL_BEGIN;k<METAL_END;++k)burned.X[k]*=(initial.Z()+2*captures)/initial.Z();
  const double scale=radioactive_inventory_scale(initial);
  require(burned.Z()>initial.Z(),"CN test must create additional metal mass");
  require(std::abs(burned.sum()-1)<1e-14,"CN test must conserve baryons");
  require(std::abs(scale*radioactive_carrier(burned)/initial.Z()-1)<1e-14,"CN proton capture creates radioactive inventory");
  auto low=burned,high=burned;
  for(std::size_t k=METAL_BEGIN;k<METAL_END;++k){low.X[k]*=.5;high.X[k]*=1.5;}
  for(std::size_t k=0;k<3;++k){(*low.cn_molality)[k]*=.5;(*high.cn_molality)[k]*=1.5;}
  low[Species::He4]+=.5*burned.Z();high[Species::He4]-=.5*burned.Z();
  require(std::abs(scale*.5*(radioactive_carrier(low)+radioactive_carrier(high))/initial.Z()-1)<1e-14,
          "redistribution of metals changes the total radioactive inventory");
}
// 48Ca double beta must dominate the deposited power from 1e17 to 1e20 yr.
void plateau() {
  const RadioactiveHeating h;const auto ca=index(h,"Ca48");
  for(double age:{1e18,1e19}) {
    const double t=age*year;const auto r=h.rates(t);
    const auto& b=h.nuclides()[ca].branches.front();
    const double calcium=h.decay_constant(ca)*h.number_per_metal(ca,t)*b.deposited_MeV*1.602176634e-6;
    require(calcium>.8*r.deposited_per_metal,"48Ca does not dominate the late plateau");
  }
}
// Structure: the radioactive source enters exactly like an equal constant
// nuclear source, and an inactive source leaves every residual unchanged.
constexpr double Rg=constants::R_gas/.6;
struct Gas final:Eos {
  EosState eval(double T,double rho,const Composition&)const override {
    EosState s;s.P=Rg*rho*T;s.E=1.5*Rg*T;s.cv=1.5*Rg;s.cp=2.5*Rg;s.delta=s.chiT=s.chiRho=1;s.grad_ad=.4;return s;}
  EosResponse eval_with_derivatives(double T,double rho,const Composition& c)const override {EosResponse s;s.state=eval(T,rho,c);return s;}
  const char* name()const override{return "ideal gas";}
};
struct Radiation final:Opacity {
  OpacityState eval(double,double,const Composition&)const override{return {1,0,0};}
  const char* name()const override{return "constant opacity";}
};
struct Constant final:Nuclear {
  double per_metal{};
  NuclearState eval(double,double,const Composition& c)const override{NuclearState s;s.eps=per_metal*c.Z();return s;}
  const char* name()const override{return "constant source per metal mass";}
};
void structure_source() {
  Model m;m.M=5e31;m.m={1e31,2e31,3e31,4e31,5e31};
  for(std::size_t i=0;i<m.m.size();++i) {
    auto c=solar_scaled(.5,.01+.01*static_cast<double>(i));c.basis=AbundanceBasis::baryon_mass;
    const double rho=1e3*std::exp(-.2*static_cast<double>(i));
    m.y.push_back({std::log(2e9*(1+.1*static_cast<double>(i))),std::log(rho),std::log(1e6),1e30});
    m.comp.push_back(c);
  }
  m.y[0].lnr=std::log(3*m.m[0]/(4*M_PI*m.rho(0)))/3;
  const auto rates=RadioactiveHeating().rates(3.9e12*year);
  Gas eos;Radiation opacity;Constant none,equal;equal.per_metal=rates.deposited_per_metal;
  Physics base{&eos,&opacity,&none};Physics nuclear{&eos,&opacity,&equal};
  Physics radioactive=base;radioactive.radioactive=rates;
  Physics inactive=base;inactive.radioactive={};
  for(std::size_t i=0;i+1<m.size();++i) {
    require(zone_equations(m,i,radioactive,1e10,&m)==zone_equations(m,i,nuclear,1e10,&m),
        "radioactive source differs from an equal nuclear source");
    require(zone_equations(m,i,inactive,1e10,&m)==zone_equations(m,i,base,1e10,&m),
        "inactive radioactive source changes a residual");
    require(zone_equations(m,i,radioactive,1e10,&m)!=zone_equations(m,i,base,1e10,&m),
        "active radioactive source has no effect");
  }
}
// A manufactured heating-dominated thermal evolution at fixed density.
// Radioactivity supplies both an internal-energy increase and outward light;
// escaping radioactive neutrinos must not be subtracted a second time.
void heating_dominated_balance() {
  Gas eos;Radiation opacity;Constant none;Physics p{&eos,&opacity,&none};
  RadioactiveHeating h;
  const double age=1e14*year,dt=2e14*year;
  p.radioactive=h.average_rates(age,dt);p.radioactive_inventory_scale=1e7;
  Model old;old.M=5e31;old.m={1e29,3e30,3.2e30,4.9e31,5e31};old.age=age;
  old.luminosity_grid=LuminosityGrid::volume_faces;
  for(std::size_t i=0;i<old.m.size();++i) {
    auto c=solar_scaled(.5,.01+.01*static_cast<double>(i));c.basis=AbundanceBasis::baryon_mass;
    old.comp.push_back(c);old.y.push_back({std::log(2e9*(1+.1*static_cast<double>(i))),std::log(1e3),std::log(1e6),0});
  }
  Model end=old;end.age+=dt;const auto mass=nodal_mass_weights(old);double light=0;
  for(std::size_t i=0;i<old.size();++i) {
    const double deposited=p.radioactive_inventory_scale*radioactive_carrier(end.comp[i])*h.interval_energy(age,dt).deposited_per_metal;
    end.y[i].lnT=std::log(old.T(i)+.4*deposited/(1.5*Rg));
    light+=.6*mass[i]*deposited/dt;end.y[i].L=light;
  }
  require(end.T(4)>1.01*old.T(4),"source-dominated test deposits negligible heat");
  double error=std::abs(central_residual(end,p,dt,&old).f[1]);
  for(std::size_t i=0;i+1<end.size();++i)
    error=std::max(error,std::abs(zone_equations(end,i,p,dt,&old)[2])*mass[i+1]);
  require(error/light<1e-10,"heating-dominated structure does not balance integrated deposition");
  auto wrong=p;wrong.radioactive=h.rates(age+dt);
  double wrong_error=std::abs(central_residual(end,wrong,dt,&old).f[1]);
  for(std::size_t i=0;i+1<end.size();++i)
    wrong_error=std::max(wrong_error,std::abs(zone_equations(end,i,wrong,dt,&old)[2])*mass[i+1]);
  require(wrong_error/light>.01,"test cannot distinguish endpoint heating from interval energy");
}
} // namespace
int main() {
  try {
    bateman_against_integration();chain_conservation();ledger();options_and_proton_decay();plateau();structure_source();
    interval_energy();conserved_inventory();heating_dominated_balance();
    const RadioactiveHeating h;
    for(double age:{3.904e12,1e16,1e17,1e19,1e20,1e21}) {
      const auto r=h.rates(age*year);
      std::printf("age %.3e yr: deposited %.4e, neutrino %.4e erg/s per gram of metal\n",age,r.deposited_per_metal,r.neutrino_per_metal);
    }
  } catch(const std::exception& e){std::cerr<<"FAILED after "<<checks<<" checks: "<<e.what()<<"\n";return 1;}
  std::cout<<"radioactive heating: "<<checks<<" checks passed\n";return 0;
}

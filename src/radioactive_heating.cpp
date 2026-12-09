#include "ember/radioactive_heating.hpp"
#include "ember/constants.hpp"
#include "ember/nuclear_cn.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace ember {
namespace {
constexpr double year=31557600.,MeV=1.602176634e-6,avogadro=6.02214076e23;
// Asplund et al. (2009) present-solar hydrogen mass fraction and metallicity.
constexpr double pattern_X=.7381,pattern_Z=.0134;
// Double-beta electrons carry about 0.35 Q (0.30-0.40 Q); antineutrinos escape.
constexpr double bb=.35;
// Propagate up to three successive decays, retaining each integrated decay
// count as a separate variable. Scaling and squaring avoids subtracting
// nearly equal cumulative counts for a short interval at a large age.
std::array<double,6> chain_evolution(const std::vector<double>& rates,
    const std::vector<double>& initial,double duration) {
  const auto n=rates.size(),size=2*n;
  if(n==0 || n>3 || initial.size()!=n)
    throw std::logic_error("radioactive heating: unsupported chain size");
  using Matrix=std::array<std::array<long double,6>,6>;
  const auto multiply=[size](const Matrix&a,const Matrix&b) {
    Matrix out{};
    for(std::size_t i=0;i<size;++i)for(std::size_t k=0;k<size;++k)if(a[i][k]!=0)
      for(std::size_t j=0;j<size;++j)out[i][j]+=a[i][k]*b[k][j];
    return out;
  };
  const double extent=*std::max_element(rates.begin(),rates.end())*duration;
  if(!std::isfinite(extent))throw std::invalid_argument("radioactive heating: interval overflow");
  const int squares=extent>.125?static_cast<int>(std::ceil(std::log2(extent/.125))):0;
  const double step=std::ldexp(duration,-squares);
  Matrix generator{},exponential{},term{};
  for(std::size_t i=0;i<size;++i)exponential[i][i]=term[i][i]=1;
  for(std::size_t i=0;i<n;++i) {
    generator[i][i]=-rates[i]*step;
    if(i+1<n)generator[i+1][i]=rates[i]*step;
    generator[n+i][i]=rates[i]*step;
  }
  for(unsigned order=1;order<=18;++order) {
    term=multiply(term,generator);
    for(std::size_t i=0;i<size;++i)for(std::size_t j=0;j<size;++j) {
      term[i][j]/=order;exponential[i][j]+=term[i][j];
    }
  }
  for(int i=0;i<squares;++i)exponential=multiply(exponential,exponential);
  std::array<double,6> out{};
  for(std::size_t i=0;i<size;++i)for(std::size_t j=0;j<n;++j)
    out[i]+=static_cast<double>(exponential[i][j]*initial[j]);
  return out;
}
RadioactiveHeating::Branch alpha(double q){return {1,q,0};}
RadioactiveHeating::Branch beta(double q,double mean){return {1,mean,q-mean};}
RadioactiveHeating::Branch double_beta(double fraction,double q,double gamma=0) {
  // q is the endpoint to the daughter state; gamma is its de-excitation energy.
  return {fraction,bb*q+gamma,(1-bb)*q};
}
std::vector<RadioactiveHeating::Nuclide> measured_table() {
  using N=RadioactiveHeating::Nuclide;
  // log eps (H=12), isotope atom fraction, half-life (yr), Q values (MeV).
  // Half-lives and Q values are standard compilations (NUBASE/ENSDF; 2nu double
  // beta: Pritychenko & Tretyak, arXiv:2503.19130, Table D).
  std::vector<N> t={
    {"Gd152","alpha","alpha to 148Sm ground",1.07,.0020,1.08e14,{alpha(2.205)}},
    {"Sm148","alpha","alpha to 144Nd ground; fed by 152Gd",.96,.1124,6.3e15,{alpha(1.986)}},
    {"Nd144","alpha","alpha to 140Ce ground; fed by 148Sm",1.45,.2380,2.29e15,{alpha(1.905)}},
    {"Pt190","alpha","alpha to 186Os ground",1.62,.00012,4.83e11,{alpha(3.249)}},
    {"Os186","alpha","alpha to 182W ground; fed by 190Pt",1.40,.0159,2.0e15,{alpha(2.822)}},
    {"Bi209","alpha","alpha to 205Tl ground",.65,1,2.01e19,{alpha(3.137)}},
    {"Eu151","alpha","alpha to 147Pm ground",.52,.4781,4.6e18,{alpha(1.964)}},
    {"W180","alpha","alpha to 176Hf ground",.85,.0012,1.8e18,{alpha(2.509)}},
    {"Hf174","alpha","alpha to 170Yb ground",.85,.0016,2.0e15,{alpha(2.497)}},
    {"In115","beta-","4th-forbidden to 115Sn ground, Q 0.497, mean electron 0.152",.78,.9571,4.41e14,{beta(.497,.152)}},
    {"Cd113","beta-","4th-forbidden to 113In ground, Q 0.324, mean electron 0.093",1.71,.1222,8.0e15,{beta(.324,.093)}},
    // EC to the 1.554 MeV 2+ state of 50Ti; the beta- branch to 50Cr is unobserved (bounded below 2%).
    {"V50","EC","continuum EC to 50Ti 2+ (1.554 MeV gamma deposited), Q_EC 2.208",3.96,.0025,2.67e17,{{1,1.554,2.208-1.554}}},
    {"Ca48","2vbb","2nu double beta to 48Ti ground",6.34,.00187,5.96e19,{double_beta(1,4.268)}},
    {"Zr96","2vbb","2nu double beta to 96Mo ground",2.58,.0280,2.335e19,{double_beta(1,3.356)}},
    {"Cd116","2vbb","2nu double beta to 116Sn ground",1.71,.0751,2.738e19,{double_beta(1,2.813)}},
    {"Se82","2vbb","2nu double beta to 82Kr ground",3.34,.0882,9.16e19,{double_beta(1,2.998)}},
    {"Te130","2vbb","2nu double beta to 130Xe ground",2.18,.3408,8.69e20,{double_beta(1,2.527)}},
    {"Ge76","2vbb","2nu double beta to 76Se ground",3.65,.0775,1.745e21,{double_beta(1,2.039)}},
    {"Xe136","2vbb","2nu double beta to 136Ba ground",2.24,.0886,2.240e21,{double_beta(1,2.458)}},
    {"Te128","2vbb","2nu double beta to 128Xe ground",2.18,.3174,2.167e24,{double_beta(1,.866)}},
    // Partial half-lives combine as rates, with branch fractions from those rates.
    {"Mo100","2vbb","2nu double beta; 0+1 branch at 1.131 MeV",1.94,.0974,1/(1/7.08e18+1/6.92e20),
      {double_beta(6.92e20/(7.08e18+6.92e20),3.034),double_beta(7.08e18/(7.08e18+6.92e20),3.034-1.131,1.131)}},
    {"Nd150","2vbb","2nu double beta; 0+1 branch at 0.740 MeV",1.45,.0564,1/(1/1.160e19+1/1.17e20),
      {double_beta(1.17e20/(1.160e19+1.17e20),3.371),double_beta(1.160e19/(1.160e19+1.17e20),3.371-.740,.740)}},
    // 2nu double electron capture: escaping neutrinos only in an ionized medium.
    {"Kr78","2vECEC","2nu ECEC to 78Se ground; no vacancy cascade in plasma",3.25,.00355,9.2e21,{{1,0,2.848}}},
    {"Xe124","2vECEC","2nu ECEC to 124Te ground; no vacancy cascade in plasma",2.24,.00095,1.8e22,{{1,0,2.857}}},
  };
  auto index=[&](const char* name){for(std::size_t i=0;i<t.size();++i)if(t[i].name==name)return static_cast<int>(i);
    throw std::logic_error("radioactive table: missing nuclide");};
  // parent: the nuclide whose decay produces this one.
  t[index("Sm148")].parent=index("Gd152");
  t[index("Nd144")].parent=index("Sm148");
  t[index("Os186")].parent=index("Pt190");
  return t;
}
} // namespace

double radioactive_carrier(const Composition& c) {
  if(c.cn_mass_convention==CNMassConvention::explicit_metal_mass) {
    if(!c.cn_molality)throw std::invalid_argument("radioactive heating: missing explicit CN inventory");
    return cn_inert_metal_fraction(c.Z(),*c.cn_molality);
  }
  return c.Z();
}
double radioactive_inventory_scale(const Composition& initial) {
  const double z=initial.Z(),inert=radioactive_carrier(initial);
  if(z==0)return 0;
  if(!(std::isfinite(z+inert) && inert>0 && z>=inert))
    throw std::invalid_argument("radioactive heating: invalid initial metal inventory");
  return z/inert;
}

RadioactiveHeating::RadioactiveHeating(RadioactiveOptions o):table_(measured_table()),options_(o) {
  if(!(std::isfinite(o.electron_capture_rate_factor) && o.electron_capture_rate_factor>0)
      || !(std::isfinite(o.proton_lifetime_years) && o.proton_lifetime_years>=0)
      || !(o.proton_deposited_fraction>=0 && o.proton_deposited_fraction<=1))
    throw std::invalid_argument("radioactive heating: invalid options");
  for(const auto& n:table_) {
    double sum=0;for(const auto& b:n.branches)sum+=b.fraction;
    if(std::abs(sum-1)>1e-12)throw std::logic_error("radioactive heating: branch fractions do not sum to one");
    initial_.push_back(std::pow(10.,n.log_eps-12)*pattern_X*avogadro*n.isotope_fraction/pattern_Z);
    lambda_.push_back(std::log(2.)/(n.half_life_years*year)*(n.mode=="EC"?o.electron_capture_rate_factor:1.));
  }
}
std::vector<std::vector<std::size_t>> RadioactiveHeating::paths(std::size_t k) const {
  // All feeding paths ending at k, each listed from its first ancestor to k.
  std::vector<std::vector<std::size_t>> out{{k}};
  for(int p=table_[k].parent;p>=0;p=table_[p].parent) {
    auto path=out.back();path.insert(path.begin(),static_cast<std::size_t>(p));out.push_back(path);
  }
  return out;
}
double RadioactiveHeating::number_per_metal(std::size_t k,double t) const {
  if(k>=table_.size() || !(std::isfinite(t)&&t>=0))
    throw std::invalid_argument("radioactive heating: invalid nuclide or age");
  if(table_[k].parent<0)return initial_[k]*std::exp(-lambda_[k]*t);
  const auto path=paths(k).back();std::vector<double> rates,initial;
  for(auto i:path){rates.push_back(lambda_[i]);initial.push_back(initial_[i]);}
  if(*std::min_element(rates.begin(),rates.end())*t>800)return 0;
  return chain_evolution(rates,initial,t)[path.size()-1];
}
double RadioactiveHeating::decays_per_metal(std::size_t k,double t) const {
  if(k>=table_.size() || !(std::isfinite(t)&&t>=0))
    throw std::invalid_argument("radioactive heating: invalid nuclide or age");
  return interval_decays(k,0,t);
}
double RadioactiveHeating::interval_decays(std::size_t k,double t,double dt) const {
  if(table_[k].parent<0)
    return -initial_[k]*std::exp(-lambda_[k]*t)*std::expm1(-lambda_[k]*dt);
  const auto path=paths(k).back();std::vector<double> rates,initial;
  for(auto i:path){rates.push_back(lambda_[i]);initial.push_back(number_per_metal(i,t));}
  if(std::all_of(initial.begin(),initial.end(),[](double x){return x==0;}))return 0;
  return chain_evolution(rates,initial,dt)[2*path.size()-1];
}
RadioactiveRates RadioactiveHeating::rates(double t) const {
  if(!(std::isfinite(t) && t>=0))throw std::invalid_argument("radioactive heating: invalid age");
  if(options_.proton_lifetime_years>0 && t/year>=.01*options_.proton_lifetime_years)
    throw std::domain_error("baryon-decay heating requires age below 0.01 lifetime; mass-loss evolution is not implemented");
  RadioactiveRates out;
  for(std::size_t k=0;k<table_.size();++k) {
    const double activity=lambda_[k]*number_per_metal(k,t);
    for(const auto& b:table_[k].branches) {
      out.deposited_per_metal+=activity*b.fraction*b.deposited_MeV*MeV;
      out.neutrino_per_metal+=activity*b.fraction*b.neutrino_MeV*MeV;
    }
  }
  if(options_.proton_lifetime_years>0) {
    const double rate=constants::c*constants::c/(options_.proton_lifetime_years*year);
    out.deposited_per_mass=options_.proton_deposited_fraction*rate;
    out.neutrino_per_mass=(1-options_.proton_deposited_fraction)*rate;
  }
  return out;
}
RadioactiveEnergy RadioactiveHeating::interval_energy(double t,double dt) const {
  if(!(std::isfinite(t)&&t>=0&&std::isfinite(dt)&&dt>=0))
    throw std::invalid_argument("radioactive heating: invalid interval");
  if(options_.proton_lifetime_years>0 && (t/year+dt/year)>=.01*options_.proton_lifetime_years)
    throw std::domain_error("baryon-decay interval exceeds the heating-only approximation");
  RadioactiveEnergy out;
  for(std::size_t k=0;k<table_.size();++k) {
    const double decays=interval_decays(k,t,dt);
    for(const auto& b:table_[k].branches) {
      out.deposited_per_metal+=decays*b.fraction*b.deposited_MeV*MeV;
      out.neutrino_per_metal+=decays*b.fraction*b.neutrino_MeV*MeV;
    }
  }
  const auto rate=rates(t);
  out.deposited_per_mass=rate.deposited_per_mass*dt;
  out.neutrino_per_mass=rate.neutrino_per_mass*dt;
  return out;
}
RadioactiveRates RadioactiveHeating::average_rates(double t,double dt) const {
  if(!(std::isfinite(dt)&&dt>0))throw std::invalid_argument("radioactive heating: positive duration required");
  const auto e=interval_energy(t,dt);
  return {e.deposited_per_metal/dt,e.neutrino_per_metal/dt,
          e.deposited_per_mass/dt,e.neutrino_per_mass/dt};
}
double RadioactiveHeating::released_per_metal(double t0,double t1) const {
  if(!(std::isfinite(t1)&&t1>=t0))throw std::invalid_argument("radioactive heating: invalid endpoint age");
  const auto e=interval_energy(t0,t1-t0);
  return e.deposited_per_metal+e.neutrino_per_metal;
}
} // namespace ember

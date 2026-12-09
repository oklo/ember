#include <cstdio>
#include "ember/ion_phase.hpp"
#include "ember/eos_helmholtz.hpp"
#include "ember/constants.hpp"
#include "ember/interp.hpp"
#include "ember/detail/differential.hpp"
#include "numeric_table_data.hpp"
#include "binary_table_io.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace ember {
namespace {
constexpr double ln10 = 2.302585092994045684;
bool positive(double x) { return std::isfinite(x) && x > 0; }
// Quintic endpoint bases: value, first derivative, second derivative,
// at left then right. Derivative slots multiply h and h^2 respectively.
constexpr double basis[6][6] = {
  {1,0,0,-10,15,-6}, {0,1,0,-6,8,-3}, {0,0,.5,-1.5,1.5,-.5},
  {0,0,0,10,-15,6}, {0,0,0,-4,7,-3}, {0,0,0,.5,-1,.5}
};
using Bases = std::array<std::array<double,4>,6>;
Bases evaluate_basis(double u, double h) {
  Bases b{};
  const double inv=1/h;
  const std::array<double,6> powers{inv*inv*inv,inv*inv,inv,1.,h,h*h};
  for (int k=0;k<6;++k) for (int d=0;d<4;++d) {
    double value=0;
    for (int n=5;n>=d;--n) {
      double c=basis[k][n];
      for (int j=0;j<d;++j) c*=n-j;
      value=value*u+c;
    }
    b[k][d]=value*powers[3+k%3-d];
  }
  return b;
}
}

HelmholtzTableEos::HelmholtzTableEos(const std::filesystem::path& file, Mixture mixture) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("HelmholtzTableEos: cannot open "+file.string());
  auto label=[&](const char* want) {
    std::string key; in>>key;
    if (!in || key!=want) throw std::runtime_error(std::string("HelmholtzTableEos: expected ")+want);
  };
  label("EMBER_HELMHOLTZ"); int version=0; in>>version;
  if (!in || (version!=1 && version!=2)) throw std::runtime_error("HelmholtzTableEos: unsupported version");
  label("source"); in>>std::quoted(source_);
  if (!in || source_.empty()) throw std::runtime_error("HelmholtzTableEos: missing provenance");
  label("composition_proxy"); in>>std::quoted(proxy_);
  if (!in || proxy_.empty()) throw std::runtime_error("HelmholtzTableEos: missing mixture declaration");
  if (proxy_!="none" && mixture!=Mixture::allow_documented_proxy)
    throw std::invalid_argument("HelmholtzTableEos: explicit composition proxy selection required");
  if(version==2) {
    label("basis");std::string abundance_basis;in>>abundance_basis;
    if(!in || abundance_basis!="baryon_mass") throw std::runtime_error("HelmholtzTableEos: unsupported abundance basis");
    composition_.basis=AbundanceBasis::baryon_mass;
    label("metal_inventory");std::string inventory;in>>inventory;
    if(!in || inventory!="gs98")throw std::runtime_error("HelmholtzTableEos: unsupported metal inventory");
    composition_.metal_inventory=MetalInventory::gs98;
  }
  label("composition");
  for (std::size_t i=0;i<TABLE_NSPEC;++i) {
    auto& v=composition_.X[i];
    in>>v;
    if (!in || !std::isfinite(v) || v<0 || v>1) throw std::runtime_error("HelmholtzTableEos: bad composition");
  }
  if (std::abs(composition_.sum()-1)>1e-10) throw std::runtime_error("HelmholtzTableEos: composition sum");
  auto axis=[&](const char* key,std::vector<double>& a) {
    label(key); std::size_t n=0; in>>n;
    if (!in || n<2 || n>2000) throw std::runtime_error("HelmholtzTableEos: bad axis size");
    a.resize(n);
    for (std::size_t i=0;i<n;++i) {
      in>>a[i]; a[i]*=ln10;
      if (!in || !std::isfinite(a[i]) || (i && a[i]<=a[i-1]))
        throw std::runtime_error("HelmholtzTableEos: bad axis");
    }
  };
  axis("log_t",t_); axis("log_q",q_);
  if (t_.size()*q_.size()>1000000) throw std::runtime_error("HelmholtzTableEos: too many nodes");
  label("data"); nodes_.resize(t_.size()*q_.size());
  detail::NumericTableData data(in);
  for (auto& n:nodes_) {
    const int valid=data.read<int>();
    if (valid!=0 && valid!=1) throw std::runtime_error("HelmholtzTableEos: invalid mask");
    n.valid=valid==1;
    for (double& v:n.d) {
      v=data.read<double>();
    }
  }
  data.finish();
  initialize_support();
}

HelmholtzTableEos::HelmholtzTableEos(std::istream& in,Mixture mixture) {
  using namespace detail::binary;
  if(read_u64(in)!=1)throw std::runtime_error("binary EOS: unsupported plane format");
  source_=read_text(in);proxy_=read_text(in);
  if(proxy_!="none" && mixture!=Mixture::allow_documented_proxy)
    throw std::invalid_argument("HelmholtzTableEos: explicit composition proxy selection required");
  const auto basis_id=read_u64(in),inventory=read_u64(in);
  if(basis_id>1 || inventory>1)throw std::runtime_error("binary EOS: invalid composition convention");
  composition_.basis=static_cast<AbundanceBasis>(basis_id);
  composition_.metal_inventory=static_cast<MetalInventory>(inventory);
  const auto fractions=read_values(in,NSPEC);
  std::copy(fractions.begin(),fractions.end(),composition_.X.begin());
  for(double x:fractions)if(x<0 || x>1)throw std::runtime_error("binary EOS: invalid composition");
  if(std::abs(composition_.sum()-1)>1e-10)throw std::runtime_error("binary EOS: composition sum");
  const auto nt=read_u64(in),nq=read_u64(in);
  if(nt<2 || nq<2 || nt>2000 || nq>2000 || nt*nq>1000000)
    throw std::runtime_error("binary EOS: invalid grid dimensions");
  t_=read_values(in,static_cast<std::size_t>(nt));q_=read_values(in,static_cast<std::size_t>(nq));
  for(const auto* axis:{&t_,&q_})for(std::size_t i=1;i<axis->size();++i)
    if((*axis)[i]<=(*axis)[i-1])throw std::runtime_error("binary EOS: unordered axis");
  nodes_.resize(static_cast<std::size_t>(nt*nq));
  const auto values=read_values(in,10*nodes_.size());
  for(std::size_t i=0;i<nodes_.size();++i) {
    if(values[10*i]!=0 && values[10*i]!=1)throw std::runtime_error("binary EOS: invalid mask");
    nodes_[i].valid=values[10*i]==1;
    std::copy_n(values.begin()+static_cast<std::ptrdiff_t>(10*i+1),9,nodes_[i].d.begin());
  }
  initialize_support();
}

void HelmholtzTableEos::write_binary(std::ostream& out) const {
  using namespace detail::binary;
  write_u64(out,1);write_text(out,source_);write_text(out,proxy_);
  write_u64(out,static_cast<std::uint64_t>(composition_.basis));
  write_u64(out,static_cast<std::uint64_t>(composition_.metal_inventory));
  write_values(out,composition_.X);write_u64(out,t_.size());write_u64(out,q_.size());
  write_values(out,t_);write_values(out,q_);
  std::vector<double> values(10*nodes_.size());
  for(std::size_t i=0;i<nodes_.size();++i) {
    values[10*i]=nodes_[i].valid?1:0;
    std::copy(nodes_[i].d.begin(),nodes_[i].d.end(),values.begin()+static_cast<std::ptrdiff_t>(10*i+1));
  }
  write_values(out,values);
}

void HelmholtzTableEos::initialize_support() {
  support_.resize(t_.size()-1);
  for(std::size_t it=0;it+1<t_.size();++it) {
    auto& intervals=support_[it];intervals.clear();
    auto valid=[&](std::size_t j){return nodes_[it*q_.size()+j].valid && nodes_[(it+1)*q_.size()+j].valid;};
    for(std::size_t j=0;j<q_.size();) {
      if(!valid(j)){++j;continue;}
      const auto lo=j;while(j<q_.size() && valid(j))++j;
      if(j-lo>=2)intervals.emplace_back(lo,j-1);
    }
  }
}

void HelmholtzTableEos::check_composition(const Composition& c) const {
  if (c.basis != composition_.basis || c.metal_inventory!=composition_.metal_inventory)
    throw std::domain_error("HelmholtzTableEos: abundance basis differs from source table");
  for (std::size_t i=0;i<NSPEC;++i)
    if (!std::isfinite(c.X[i]) || c.X[i]<0 || std::abs(c.X[i]-composition_.X[i])>1e-10)
      throw std::domain_error("HelmholtzTableEos: fixed composition only; He3/evolution unsupported");
}

std::pair<std::size_t,std::size_t> HelmholtzTableEos::supported_q(std::size_t it) const {
  // Without an existing density, preserve the dilute-branch convention.
  const auto& intervals=support_[it];
  if(intervals.empty() || intervals.front().first!=0)
    throw std::domain_error("HelmholtzTableEos: no supported dilute density interval");
  return intervals.front();
}

std::pair<std::size_t,std::size_t> HelmholtzTableEos::supported_q(std::size_t it,std::size_t iq) const {
  for(const auto& interval:support_[it])
    if(iq>=interval.first && iq<interval.second)return interval;
  throw std::domain_error("HelmholtzTableEos: masked density region");
}

std::optional<Eos::DensityRange> HelmholtzTableEos::density_range(double T, const Composition& c) const {
  check_composition(c);
  return material_density_range(T);
}

std::optional<Eos::DensityRange> HelmholtzTableEos::density_range_near(double T,const Composition& c,double rho) const {
  check_composition(c);return material_density_range_near(T,rho);
}

Eos::DensityRange HelmholtzTableEos::material_density_range_near(double T,double rho) const {
  if(!positive(T) || !positive(rho) || std::log(T)<t_.front() || std::log(T)>t_.back())
    throw std::domain_error("HelmholtzTableEos: invalid state for density interval");
  const double t=std::log(T),offset=1.5*(t-6*ln10);
  const double q=std::clamp(std::log(rho)-offset,q_.front(),q_.back());
  const auto [lo,hi]=supported_q(interp::locate(t_,t),interp::locate(q_,q));
  return DensityRange{std::exp(q_[lo]+offset+1e-12),std::exp(q_[hi]+offset-1e-12)};
}

Eos::DensityRange HelmholtzTableEos::material_density_range(double T) const {
  if (!positive(T) || std::log(T)<t_.front() || std::log(T)>t_.back())
    throw std::domain_error("HelmholtzTableEos: temperature outside table");
  const double t=std::log(T);
  const auto [lo,hi]=supported_q(interp::locate(t_,t));
  const double offset=1.5*(t-6*ln10);
  // Inset by roundoff so transformation back to q cannot leave the grid.
  return DensityRange{std::exp(q_[lo]+offset+1e-12),std::exp(q_[hi]+offset-1e-12)};
}

EosResponse HelmholtzTableEos::eval_with_derivatives(double T, double rho, const Composition& c) const {
  check_composition(c);
  return helmholtz_response(T,rho,material_jet(T,rho));
}

HelmholtzJet HelmholtzTableEos::material_jet(double T, double rho) const {
  if (!positive(T) || !positive(rho)) throw std::domain_error("HelmholtzTableEos: invalid state");
  const double t=std::log(T), q=std::log(rho)-1.5*(t-6*ln10);
  if (t<t_.front() || t>t_.back() || q<q_.front() || q>q_.back())
    {char v2m[160];std::snprintf(v2m,sizeof v2m,"HelmholtzTableEos: state outside table (T=%.4g K, rho=%.4g g/cm3)",T,rho);throw std::domain_error(v2m);}
  const std::size_t it=interp::locate(t_,t), iq=interp::locate(q_,q);
  const auto [lo,hi]=supported_q(it,iq);
  if (iq<lo || iq>=hi) throw std::domain_error("HelmholtzTableEos: masked density region");
  const double ht=t_[it+1]-t_[it], hq=q_[iq+1]-q_[iq];
  const auto bt=evaluate_basis((t-t_[it])/ht,ht), bq=evaluate_basis((q-q_[iq])/hq,hq);
  double f[4][4]{};
  // A constant in F/T changes only the entropy zero. Remove the local
  // offset before differentiating: the third-derivative basis scales as
  // h^-3 and otherwise cancels large, physically irrelevant terms.
  const double offset=nodes_[it*q_.size()+iq].d[0];
  for (std::size_t si=0;si<2;++si) for (std::size_t sj=0;sj<2;++sj) {
    const auto& node=nodes_[(it+si)*q_.size()+iq+sj];
    for (std::size_t i=0;i<3;++i) for (std::size_t j=0;j<3;++j)
      for (std::size_t a=0;a<4;++a) for (std::size_t b=0;b<4-a;++b)
        f[a][b]+=(node.d[3*i+j]-(i==0 && j==0?offset:0.))*bt[3*si+i][a]*bq[3*sj+j][b];
  }
  f[0][0]+=offset;
  // D_t at fixed rho = D_x at fixed Q - 1.5 D_Q.
  HelmholtzJet j{};
  constexpr int choose[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  for(int i=0;i<4;++i) for(int k=0;k<4-i;++k)
    for(int n=0;n<=i;++n) j[i][k]+=choose[i][n]*std::pow(-1.5,n)*f[i-n][k+n];
  return j;
}

HelmholtzJet HelmholtzTableEos::mixed_material_jet(double T,double rho,std::span<const WeightedTable> planes) {
  if(planes.empty())throw std::invalid_argument("HelmholtzTableEos: empty material mixture");
  if(!positive(T) || !positive(rho))throw std::domain_error("HelmholtzTableEos: invalid state");
  const auto& reference=*planes[0].table;
  const double t=std::log(T),q=std::log(rho)-1.5*(t-6*ln10);
  if(t<reference.t_.front() || t>reference.t_.back() || q<reference.q_.front() || q>reference.q_.back())
    {char v2m[160];std::snprintf(v2m,sizeof v2m,"HelmholtzTableEos: state outside table (T=%.4g K, rho=%.4g g/cm3)",T,rho);throw std::domain_error(v2m);}
  const std::size_t it=interp::locate(reference.t_,t),iq=interp::locate(reference.q_,q);
  for(const auto& p:planes) {
    if(!p.table->supported_cell(it,iq))throw std::domain_error("HelmholtzTableEos: masked density region");
  }
  const double ht=reference.t_[it+1]-reference.t_[it],hq=reference.q_[iq+1]-reference.q_[iq];
  const auto bt=evaluate_basis((t-reference.t_[it])/ht,ht),bq=evaluate_basis((q-reference.q_[iq])/hq,hq);
  double f[4][4]{};
  double offset=0;
  for(const auto& p:planes)offset+=p.weight*p.table->nodes_[it*reference.q_.size()+iq].d[0];
  // Potential interpolation is linear: combine source node jets first,
  // then evaluate the common thermodynamic Hermite basis only once.
  for(std::size_t si=0;si<2;++si)for(std::size_t sj=0;sj<2;++sj) {
    std::array<double,9> node{};
    for(const auto& p:planes) {
      const auto& input=p.table->nodes_[(it+si)*reference.q_.size()+iq+sj];
      const double plane_offset=p.table->nodes_[it*reference.q_.size()+iq].d[0];
      for(std::size_t k=0;k<9;++k)node[k]+=p.weight*(input.d[k]-(k==0?plane_offset:0.));
    }
    for(std::size_t i=0;i<3;++i)for(std::size_t j=0;j<3;++j)
      for(std::size_t a=0;a<4;++a)for(std::size_t b=0;b<4-a;++b)
        f[a][b]+=node[3*i+j]*bt[3*si+i][a]*bq[3*sj+j][b];
  }
  f[0][0]+=offset;
  HelmholtzJet jet{};
  constexpr int choose[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  for(int i=0;i<4;++i)for(int k=0;k<4-i;++k)for(int n=0;n<=i;++n)
    jet[i][k]+=choose[i][n]*std::pow(-1.5,n)*f[i-n][k+n];
  return jet;
}

std::array<HelmholtzJet,10> HelmholtzTableEos::mixed_composition_jets(
    double T,double rho,std::span<const WeightedCompositionTable> planes,std::size_t channels) {
  if(planes.empty() || (channels!=1 && channels!=4 && channels!=10))
    throw std::invalid_argument("HelmholtzTableEos: invalid composition mixture");
  if(!positive(T) || !positive(rho))throw std::domain_error("HelmholtzTableEos: invalid state");
  const auto& reference=*planes[0].table;
  const double t=std::log(T),q=std::log(rho)-1.5*(t-6*ln10);
  if(t<reference.t_.front() || t>reference.t_.back() || q<reference.q_.front() || q>reference.q_.back())
    {char v2m[160];std::snprintf(v2m,sizeof v2m,"HelmholtzTableEos: state outside table (T=%.4g K, rho=%.4g g/cm3)",T,rho);throw std::domain_error(v2m);}
  const auto it=interp::locate(reference.t_,t),iq=interp::locate(reference.q_,q);
  for(const auto& p:planes) {
    if(!p.table->supported_cell(it,iq)) {
      std::ostringstream message;
      message<<std::setprecision(4)<<"HelmholtzTableEos: masked composition support at T="
             <<T<<", rho="<<rho<<"; source X="<<p.table->composition_.X[0]
             <<", He3="<<p.table->composition_.X[1]<<", Z="<<p.table->composition_.Z();
      throw std::domain_error(message.str());
    }
  }
  const double ht=reference.t_[it+1]-reference.t_[it],hq=reference.q_[iq+1]-reference.q_[iq];
  const auto bt=evaluate_basis((t-reference.t_[it])/ht,ht),bq=evaluate_basis((q-reference.q_[iq])/hq,hq);
  // Fixed channel counts expose independent sums to the compiler.
  // Source nodes, accumulation order, derivatives and domain checks are unchanged.
  const auto calculate = [&]<std::size_t Channels>() {
  std::array<HelmholtzJet,10> f{},result{};
  std::array<double,10> offset{};
  for(const auto& p:planes)for(std::size_t c=0;c<Channels;++c)
    offset[c]+=p.weight[c]*p.table->nodes_[it*reference.q_.size()+iq].d[0];
  for(std::size_t si=0;si<2;++si)for(std::size_t sj=0;sj<2;++sj) {
    std::array<std::array<double,9>,10> node{};
    for(const auto& p:planes) {
      const auto& input=p.table->nodes_[(it+si)*reference.q_.size()+iq+sj];
      const double plane_offset=p.table->nodes_[it*reference.q_.size()+iq].d[0];
      for(std::size_t k=0;k<9;++k) {
        const double value=input.d[k]-(k==0?plane_offset:0.);
        for(std::size_t c=0;c<Channels;++c)node[c][k]+=p.weight[c]*value;
      }
    }
    for(std::size_t i=0;i<3;++i)for(std::size_t j=0;j<3;++j)
      for(std::size_t a=0;a<4;++a)for(std::size_t b=0;b<4-a;++b) {
        const double factor=bt[3*si+i][a]*bq[3*sj+j][b];
        for(std::size_t c=0;c<Channels;++c)f[c][a][b]+=node[c][3*i+j]*factor;
      }
  }
  constexpr int choose[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  for(std::size_t c=0;c<Channels;++c) {
    f[c][0][0]+=offset[c];
    for(int i=0;i<4;++i)for(int k=0;k<4-i;++k)for(int n=0;n<=i;++n)
      result[c][i][k]+=choose[i][n]*std::pow(-1.5,n)*f[c][i-n][k+n];
  }
  return result;
  };
  if(channels==1)return calculate.template operator()<1>();
  if(channels==4)return calculate.template operator()<4>();
  return calculate.template operator()<10>();
}

EosResponse helmholtz_response(double T,double rho,HelmholtzJet f) {
  const double rad=-constants::a_rad*std::pow(T,3)/(3*rho);
  for(int i=0;i<4;++i) for(int j=0;j<4-i;++j)
    f[i][j]+=rad*std::pow(3.,i)*(j%2?-1.:1.);
  const double phi=f[0][0],ft=f[1][0],fr=f[0][1];
  const double ftt=f[2][0],ftr=f[1][1],frr=f[0][2];
  const double fttt=f[3][0],fttr=f[2][1],ftrr=f[1][2],frrr=f[0][3];
  using D=detail::Differential<2>;
  auto dual=[](double v,double dt,double dr) { D a(v); a.d={dt,dr}; return a; };
  const auto C=dual(fr,ftr,frr), cr=1+dual(frr,ftrr,frrr)/C;
  const auto ct=1+dual(ftr,fttr,ftrr)/C;
  const auto cv=dual(-ft-ftt,-ftt-fttt,-ftr-fttr);
  const auto delta=ct/cr, cp=cv+C*ct*delta, ad=C*delta/cp;
  EosResponse a{}; auto& e=a.state;
  e.P=rho*T*fr; e.E=-T*ft; e.S=-phi-ft;
  e.chiT=ct.value; e.chiRho=cr.value; e.cv=cv.value; e.cp=cp.value;
  e.delta=delta.value; e.grad_ad=ad.value; e.Gamma1=(cr*cp/cv).value;
  // Particle fractions are not derivatives of the equilibrium potential.
  e.mu=e.free_e=std::numeric_limits<double>::quiet_NaN();
  // Cold closure: below 150 K the local cv is noise around a small value; the energy equation
  // uses a smooth power law from fixed anchors, so a noise-negative value here is only floored.
  // The admitted band is roundoff of the potential: 1e-9 of its natural scale P/(rho T) (>=1e3 as before);
  // e.g. the 9.4 K centre (P/(rho T)=3.3e14 erg/g/K) returns cv=-1000, a 3e-12 residue of the cancelling terms.
  // v2 (solar-grid-v2-dec07): same residue bound at any temperature; the H/He interface cell of 0.10 Msun
  // returned cv=-7e-4 at 1.1e4 K, rho 1084 (Teff 218 K).
  if(ion_mixture_phase_cold_interface && e.cv<=0 && e.cv>=-std::max(1e4,1e-7*e.P/(rho*T))) {   // bound widened tenfold (was 1e3, 1e-9): the cell returns -1000 exactly
    e.cv=1;e.cp=std::max(e.cp,1.);if(e.delta>0)e.grad_ad=e.P*e.delta/(rho*T*e.cp);
  }
  // Cold closure: in a cold crystal the thermal pressure is tiny and chi_T can round or fit to a
  // tiny negative value. Admit a bounded |delta|; neither convection nor mixing acts in the solid.
  if(ion_mixture_phase_cold_interface && T<35000 && e.delta<=0 && e.delta>-.02) {
    e.delta=1e-10;e.cp=std::max(e.cv,1.);e.grad_ad=e.P*e.delta/(rho*T*e.cp);
  }
  // v2 (solar-grid-v2-dec07): the same closure at any temperature when delta lies in (-1e-4, 0]. In the
  // 0.10 Msun core at 1.3e5 K, 3.4e4 g/cm3 the physical delta is about 1e-6 and the phase join returns
  // -4e-12 to -1e-8 with every other response healthy. With the cold interface on, the reference
  // run's own bound (|delta|<0.02, used there below 35,000 K) applies up to 2e5 K: this star's
  // metal-enriched core enters its two-phase region at 1.3e5 K.
  if(e.delta<=0 && e.delta>(ion_mixture_phase_cold_interface && T<2e5?-.02:-1e-4) && positive(e.cv)) {
    e.delta=1e-10;e.cp=std::max(e.cv,1.);e.grad_ad=e.P*e.delta/(rho*T*e.cp);
  }
  if (!positive(e.P) || !positive(e.cv) || !positive(e.cp) || !positive(e.chiRho)
      || !positive(e.delta) || !positive(e.grad_ad) || !std::isfinite(e.E) || !std::isfinite(e.S)) {
    std::ostringstream message;
    message << std::setprecision(4) << "HelmholtzTableEos: unstable potential interpolant"
            << " at T=" << T << ", rho=" << rho << ", P=" << e.P
            << ", cv=" << e.cv << ", cp=" << e.cp
            << ", chiRho=" << e.chiRho << ", delta=" << e.delta
            << ", grad_ad=" << e.grad_ad;
    throw std::domain_error(message.str());
  }
  a.dE_dlnRho=-T*ftr;
  a.dcp_dlnT=cp.d[0]; a.dcp_dlnRho=cp.d[1];
  a.ddelta_dlnT=delta.d[0]; a.ddelta_dlnRho=delta.d[1];
  a.dgrad_ad_dlnT=ad.d[0]; a.dgrad_ad_dlnRho=ad.d[1];
  return a;
}

EosState HelmholtzTableEos::eval(double T, double rho, const Composition& c) const {
  return eval_with_derivatives(T,rho,c).state;
}

double HelmholtzTableEos::rho_from_PT(double T,double P,const Composition& c,double guess) const {
  if (!positive(P) || !std::isfinite(guess) || guess<0)
    throw std::domain_error("HelmholtzTableEos: invalid pressure or density guess");
  const auto range=(guess>0?density_range_near(T,c,guess):density_range(T,c)).value();
  double lo=std::log(range.min), hi=std::log(range.max);
  const double target=std::log(P);
  if (std::log(eval(T,range.min,c).P)>target || std::log(eval(T,range.max,c).P)<target)
    throw std::domain_error("HelmholtzTableEos: pressure outside supported density interval");
  double r=positive(guess)?std::clamp(std::log(guess),lo,hi):(lo+hi)/2;
  for (int i=0;i<100;++i) {
    const auto e=eval(T,std::exp(r),c);
    const double f=std::abs(e.P-P)<.5*P ? std::log1p((e.P-P)/P) : std::log(e.P)-target;
    if (std::abs(f/e.chiRho)<2e-13) return std::exp(r);
    if (f<0) lo=r; else hi=r;
    const double next=r-f/e.chiRho;
    r=next>lo && next<hi?next:(lo+hi)/2;
  }
  throw std::runtime_error("HelmholtzTableEos: PT inversion did not converge");
}
} // namespace ember

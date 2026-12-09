#include <vector>
#include "ember/eos_variable_metal.hpp"
#include "ember/metal_group_potential.hpp"
#include "ember/constants.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/interp.hpp"
#include "composition_spline.hpp"
#include "ember/detail/taylor3.hpp"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

namespace ember {
namespace {
constexpr std::size_t second_channel(std::size_t i,std::size_t j) {
  if(i>j)std::swap(i,j);
  return 4+i*3-i*(i-1)/2+j-i;
}
// Second-order chain rule only for the three composition coordinates.
// Thermodynamic derivatives come from the source potential independently.
struct CJet {
  double value{};std::array<double,3> d{};std::array<std::array<double,3>,3> h{};
  CJet()=default;CJet(double v):value(v){}
  static CJet variable(double v,std::size_t k){CJet a(v);a.d[k]=1;return a;}
  friend CJet operator+(const CJet& a,const CJet& b) {
    CJet c(a.value+b.value);
    for(std::size_t i=0;i<3;++i){c.d[i]=a.d[i]+b.d[i];for(std::size_t j=0;j<3;++j)c.h[i][j]=a.h[i][j]+b.h[i][j];}
    return c;
  }
  friend CJet operator-(const CJet& a,const CJet& b) {
    CJet c(a.value-b.value);
    for(std::size_t i=0;i<3;++i){c.d[i]=a.d[i]-b.d[i];for(std::size_t j=0;j<3;++j)c.h[i][j]=a.h[i][j]-b.h[i][j];}
    return c;
  }
  friend CJet operator*(const CJet& a,const CJet& b) {
    CJet c(a.value*b.value);
    for(std::size_t i=0;i<3;++i){c.d[i]=a.d[i]*b.value+a.value*b.d[i];
      for(std::size_t j=0;j<3;++j)c.h[i][j]=a.h[i][j]*b.value+a.d[i]*b.d[j]+a.d[j]*b.d[i]+a.value*b.h[i][j];}
    return c;
  }
  friend CJet operator/(const CJet& a,const CJet& b) {
    if(b.value==0)throw std::domain_error("variable EOS: zero coordinate denominator");
    CJet inverse(1/b.value);
    for(std::size_t i=0;i<3;++i){inverse.d[i]=-b.d[i]/(b.value*b.value);
      for(std::size_t j=0;j<3;++j)inverse.h[i][j]=(2*b.d[i]*b.d[j]/b.value-b.h[i][j])/(b.value*b.value);}
    return a*inverse;
  }
};
std::vector<CJet> lagrange(const CJet& x,std::span<const double> nodes) {
  std::vector<CJet> result(nodes.size(),CJet(1));
  for(std::size_t i=0;i<nodes.size();++i)for(std::size_t j=0;j<nodes.size();++j)if(i!=j)
    result[i]=result[i]*(x-nodes[j])/(nodes[i]-nodes[j]);
  return result;
}
double xlogx(double x){return x>0?x*std::log(x):0.;}
bool potassium(const Gs98Metal& m){return m.charge==19 && m.mass_number==39;}
double metal_mixing(double Z) {
  double sum=0;for(const auto& m:gs98_metals)if(!potassium(m))sum+=xlogx(Z*m.fraction/m.mass_number);
  return sum;
}
double source_mixing(const Composition& c) {
  return constants::R_gas*(xlogx(c.X[0])+xlogx(c.X[1]/3+c.X[2]/4)+metal_mixing(c.Z()));
}
// All join derivatives are retained in the potential. There is no gate in
// abundance: a narrow composition gate would itself create chemical forces.
constexpr double cold_density_start=.08, cold_density_complete=.45;
constexpr double cold_full_temperature=1e5, cold_zero_temperature=3e5;
double cold_weight(double T,double rho){
  auto smooth=[](double x,double lo,double hi){if(x<=lo)return 0.;if(x>=hi)return 1.;double u=(x-lo)/(hi-lo);return u*u*u*(10+u*(-15+6*u));};
  return (1-smooth(std::log(T),std::log(cold_full_temperature),std::log(cold_zero_temperature)))*smooth(std::log(rho),std::log(cold_density_start),std::log(cold_density_complete));
}
std::array<HelmholtzJet,10> cold_join(double T,double rho,const Composition& c,std::size_t channels,
    const AdditiveVolumePotential& cold,const std::array<HelmholtzJet,10>& old){
  if(c.Z()>.04)throw std::domain_error("cold potential metal proxy limited to Z<=0.04");
  using J=detail::Taylor3<2>;
  const auto values=cold.residual_jets(T,rho,c.X[0],c.X[1],channels>1);
  std::array<HelmholtzJet,10> newer{};constexpr std::array<std::size_t,6> map{0,1,2,4,5,7};
  for(std::size_t i=0;i<6;++i)newer[map[i]]=values[i];
  if(T<=cold_full_temperature && rho>=cold_density_complete)return newer;
  auto smooth=[](const J& x,double lo,double hi){if(x.value()<=lo)return J(0);if(x.value()>=hi)return J(1);auto u=(x-lo)/(hi-lo);return u*u*u*(10+u*(-15+6*u));};
  const auto wt=1-smooth(J::variable(std::log(T),0),std::log(cold_full_temperature),std::log(cold_zero_temperature));
  const auto wr=smooth(J::variable(std::log(rho),1),std::log(cold_density_start),std::log(cold_density_complete));
  const auto weight=wt*wr;
  HelmholtzJet w{};
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)w[i][j]=weight.derivative({i,j});
  constexpr unsigned binomial[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}};
  std::array<HelmholtzJet,10> out{};
  for(std::size_t k=0;k<channels;++k){
    const unsigned composition_order=k==0?0:(k<4?1:2);
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j+composition_order<=3;++j){
      out[k][i][j]=old[k][i][j];
      for(unsigned a=0;a<=i;++a)for(unsigned b=0;b<=j;++b)
        out[k][i][j]+=binomial[i][a]*binomial[j][b]*w[a][b]*(newer[k][i-a][j-b]-old[k][i-a][j-b]);
    }
  }
  return out;
}
}

VariableMetalHelmholtzEos::VariableMetalHelmholtzEos(const std::filesystem::path& path,
    HelmholtzTableEos::Mixture mixture,LowMetalInterpolation low_metals,const std::filesystem::path& cold_potential,bool quantum_ions,
    std::optional<ColdHeliumOptions> cold_helium,IsotopeInterpolation isotopes,CompositionSlopes composition_slopes,
    IonicModel ionic_model)
    :low_metal_interpolation_(low_metals),isotope_interpolation_(isotopes),
      quantum_ions_(quantum_ions),cold_helium_(cold_helium),ionic_model_(ionic_model) {
  if(ionic_model!=IonicModel::source && ionic_model!=IonicModel::pc13)
    throw std::invalid_argument("variable EOS: unknown ionic model");
  if(ionic_model==IonicModel::pc13 && !cold_helium_)
    throw std::invalid_argument("variable EOS: PC13 ionic replacement requires the cold helium model");
  if(isotopes!=IsotopeInterpolation::tabulated && isotopes!=IsotopeInterpolation::number_density)
    throw std::invalid_argument("variable EOS: unknown helium-isotope interpolation");
  if(cold_helium_ && (!quantum_ions || !cold_potential.empty()))
    throw std::invalid_argument("variable EOS: cold liquid join requires quantum ions and no cold additive potential");
  if(cold_helium_ && cold_helium_->enriched_core)enriched_core_=enriched_core_options(*cold_helium_);
  if(!cold_potential.empty())cold_=std::make_unique<AdditiveVolumePotential>(cold_potential);
  if(low_metals!=LowMetalInterpolation::cubic && low_metals!=LowMetalInterpolation::quadratic
      && low_metals!=LowMetalInterpolation::quadratic_local)
    throw std::invalid_argument("variable EOS: unknown low-metal interpolation");
  if(mixture!=HelmholtzTableEos::Mixture::allow_documented_proxy)
    throw std::invalid_argument("variable EOS: source approximations require explicit selection");
  std::ifstream in(path,std::ios::binary);std::string key;int version{};in>>key>>version;
  const bool binary=key=="EMBER_VARIABLE_METAL_HELMHOLTZ_BINARY";
  if(!in || (!binary && key!="EMBER_VARIABLE_METAL_HELMHOLTZ") || (version!=1 && version!=2))
    throw std::runtime_error("variable EOS: invalid manifest");
  extend_metals_=version==2;
  auto axis=[&](const char* label,std::vector<double>& values,std::size_t minimum,std::size_t maximum) {
    std::size_t n{};in>>key>>n;
    if(!in || key!=label || n<minimum || n>maximum)throw std::runtime_error("variable EOS: invalid axis");
    values.resize(n);
    for(std::size_t i=0;i<n;++i){in>>values[i];if(!in || !std::isfinite(values[i]) || values[i]<0
        || values[i]>1 || (i && values[i]<=values[i-1]))throw std::runtime_error("variable EOS: invalid axis coordinate");}
  };
  axis("metals",z_,extend_metals_?4:3,extend_metals_?32:4);
  if(low_metals!=LowMetalInterpolation::cubic && (z_.size()<4 || z_.front()!=0))
    throw std::invalid_argument("variable EOS: low-metal quadratic needs zero and three positive metal planes");
  axis("hydrogen_share",u_,4,100);axis("helium3_share",v_,isotopes==IsotopeInterpolation::number_density?1:3,4);
  if(isotopes==IsotopeInterpolation::number_density && v_.front()!=0)
    throw std::invalid_argument("variable EOS: isotope mapping requires zero-He3 source planes");
  if(binary) {
    in>>key;
    if(key!="planes_binary_v1" || in.get()!='\n')throw std::runtime_error("variable EOS: invalid binary plane marker");
  }
  if(z_.back()>=1)throw std::runtime_error("variable EOS: material needs H or helium");
  // Preserve the original cubic on the first four planes. Each subsequent
  // interval matches value, first derivative and second derivative at both
  // ends. At node i, derivatives use precisely nodes i-3..i, so a later
  // source extension cannot change an earlier interval or its support.
  constexpr double basis[6][6]={
    {1,0,0,-10,15,-6},{0,1,0,-6,8,-3},{0,0,.5,-1.5,1.5,-.5},
    {0,0,0,10,-15,6},{0,0,0,-4,7,-3},{0,0,0,.5,-1,.5}};
  if(extend_metals_)for(std::size_t i=3;i+1<z_.size();++i) {
    const auto left=lagrange(CJet::variable(z_[i],0),std::span<const double>(z_).subspan(i-3,4));
    const auto right=lagrange(CJet::variable(z_[i+1],0),std::span<const double>(z_).subspan(i-2,4));
    const double h=z_[i+1]-z_[i];MetalExtension extension{};
    for(std::size_t k=0;k<5;++k) {
      const CJet a=k<4?left[k]:CJet{},b=k>0?right[k-1]:CJet{};
      const std::array<double,6> endpoint{a.value,h*a.d[0],h*h*a.h[0][0],
                                         b.value,h*b.d[0],h*h*b.h[0][0]};
      for(std::size_t n=0;n<6;++n)for(std::size_t j=0;j<6;++j)
        extension[k][n]+=endpoint[j]*basis[j][n];
    }
    metal_extensions_.push_back(extension);
  }
  bool have_pattern=false;
  for(std::size_t iz=0;iz<z_.size();++iz)for(std::size_t iu=0;iu<u_.size();++iu)
    for(std::size_t iv=0;iv<v_.size();++iv) {
      std::unique_ptr<HelmholtzTableEos> table;
      if(binary)table.reset(new HelmholtzTableEos(in,mixture));
      else {
        std::string filename;in>>std::quoted(filename);
        if(!in || filename.empty())throw std::runtime_error("variable EOS: missing source plane");
        table=std::make_unique<HelmholtzTableEos>(path.parent_path()/filename,mixture);
      }
      if(!tables_.empty() && !table->same_material_grid(*tables_.front()))
        throw std::runtime_error("variable EOS: source material grids differ");
      const auto& c=table->composition();
      const double X=(1-z_[iz])*u_[iu],Y=(1-z_[iz])*(1-u_[iu])*v_[iv];
      if(c.basis!=AbundanceBasis::baryon_mass || c.metal_inventory!=MetalInventory::gs98
          || std::abs(c.X[0]-X)>1e-12 || std::abs(c.X[1]-Y)>1e-12 || std::abs(c.Z()-z_[iz])>1e-12)
        throw std::runtime_error("variable EOS: source composition mismatch");
      if(c.Z()>0) {
        if(!have_pattern){for(std::size_t k=0;k<5;++k)metal_pattern_[k]=c.X[3+k]/c.Z();have_pattern=true;}
        for(std::size_t k=0;k<5;++k)if(std::abs(c.X[3+k]/c.Z()-metal_pattern_[k])>1e-12)
          throw std::runtime_error("variable EOS: source metal patterns differ");
      }
      const double mix=source_mixing(c);
      for(auto& node:table->nodes_)if(node.valid)node.d[0]-=mix;
      auto slope=std::make_unique<HelmholtzTableEos>(*table);
      for(auto& node:slope->nodes_)node={};
      tables_.push_back(std::move(table));slopes_.push_back(std::move(slope));
    }
  if(in>>key)throw std::runtime_error("variable EOS: trailing manifest data");
  std::map<std::pair<std::size_t,std::size_t>,detail::SplineFactor> factors;
  const auto nu=u_.size();std::vector<double> values(nu),slopes(nu),seconds(nu);
  if(composition_slopes!=CompositionSlopes::spline && composition_slopes!=CompositionSlopes::local_helium_side)
    throw std::invalid_argument("variable EOS: unknown composition slope rule");
  if(composition_slopes==CompositionSlopes::local_helium_side) {
    for(std::size_t iz=0;iz<z_.size();++iz)for(std::size_t iv=0;iv<v_.size();++iv)for(std::size_t i=0;i<nu;++i) {
      const std::size_t a=i<2?0:i-2;const std::array<std::size_t,3> s3{a,a+1,a+2};
      const double x=u_[i],x0=u_[s3[0]],x1=u_[s3[1]],x2=u_[s3[2]];
      // d/du of the Lagrange quadratic through the three planes, evaluated at u_i
      const std::array<double,3> c{((x-x1)+(x-x2))/((x0-x1)*(x0-x2)),((x-x0)+(x-x2))/((x1-x0)*(x1-x2)),((x-x0)+(x-x1))/((x2-x0)*(x2-x1))};
      for(std::size_t node=0;node<tables_[0]->nodes_.size();++node) {
        bool ok=true;for(auto k:s3)ok&=tables_[index(iz,k,iv)]->nodes_[node].valid;
        if(!ok)continue;
        auto& out=slopes_[index(iz,i,iv)]->nodes_[node];
        for(std::size_t k=0;k<9;++k) {
          out.d[k]=0;for(std::size_t m=0;m<3;++m)out.d[k]+=c[m]*tables_[index(iz,s3[m],iv)]->nodes_[node].d[k];
          if(!std::isfinite(out.d[k]))throw std::runtime_error("variable EOS: nonfinite composition slope");
        }
        out.valid=true;
      }
    }
  }else
  for(std::size_t iz=0;iz<z_.size();++iz)for(std::size_t iv=0;iv<v_.size();++iv)
    for(std::size_t node=0;node<tables_[0]->nodes_.size();++node) {
      std::size_t begin=0;
      while(begin<nu) {
        while(begin<nu && !tables_[index(iz,begin,iv)]->nodes_[node].valid)++begin;
        auto end=begin;while(end<nu && tables_[index(iz,end,iv)]->nodes_[node].valid)++end;
        const auto count=end-begin;
        if(count>=4) {
          const auto interval=std::pair{begin,end};auto factor=factors.find(interval);
          if(factor==factors.end())factor=factors.emplace(interval,detail::SplineFactor(std::span<const double>(u_).subspan(begin,count))).first;
          for(std::size_t k=0;k<9;++k) {
            for(std::size_t i=0;i<count;++i)values[i]=tables_[index(iz,begin+i,iv)]->nodes_[node].d[k];
            factor->second.slopes(std::span<const double>(values).first(count),std::span<double>(slopes).first(count),std::span<double>(seconds).first(count));
            for(std::size_t i=0;i<count;++i) {
              if(!std::isfinite(slopes[i]))throw std::runtime_error("variable EOS: nonfinite composition slope");
              auto& out=slopes_[index(iz,begin+i,iv)]->nodes_[node];out.d[k]=slopes[i];out.valid=true;
            }
          }
        }
        begin=end<nu?end+1:end;
      }
    }
  for(auto& p:slopes_)p->initialize_support();
}

VariableMetalHelmholtzEos::Weights VariableMetalHelmholtzEos::weights(const Composition& c,std::size_t channels,bool isotope_map) const {
  if(c[Species::H2]!=0)throw std::domain_error("variable EOS: select an explicit deuterium material approximation");
  if(c.basis!=AbundanceBasis::baryon_mass || c.metal_inventory!=MetalInventory::gs98 || std::abs(c.sum()-1)>1e-10)
    throw std::domain_error("variable EOS: normalized baryonic GS98 composition required");
  for(double x:c.X)if(!std::isfinite(x) || x<0)throw std::domain_error("variable EOS: invalid abundance");
  const double metal=c.Z();
  if(metal>=1)throw std::domain_error("variable EOS: empty H/He material");
  for(std::size_t k=0;k<5;++k)if(std::abs(c.X[3+k]-metal*metal_pattern_[k])>1e-12)
    throw std::domain_error("variable EOS: changed relative metal pattern");
  auto H=CJet::variable(c.X[0],0),Y=CJet::variable(c.X[1],1),Z=CJet::variable(metal,2);
  if(isotope_map) {const auto f=1+Y/3;H=H/f;Z=Z/f;Y=CJet(0);}
  auto u=H/(1-Z);CJet v;
  if(isotope_map) {
    // The source sees helium nuclei only; the original isotope entropy and
    // quantum contribution are restored at the physical composition.
    v=CJet(0);
  }else if(c.X[1]+c.X[2]>0) {
    auto helium=1-H-Z;helium.value=c.X[1]+c.X[2];v=Y/helium;
  }else if(channels!=1)throw std::domain_error("variable EOS: pure-H composition derivatives require a different reference species");
  auto bracket=[](CJet& x,const std::vector<double>& axis) {
    if(x.value<axis.front()-2e-14 || x.value>axis.back()+2e-14)
      throw std::domain_error("variable EOS: composition outside source family");
    x.value=std::clamp(x.value,axis.front(),axis.back());
  };
  auto z=Z;bracket(u,u_);bracket(v,v_);bracket(z,z_);
  const auto iu=interp::locate(u_,u.value);const double h=u_[iu+1]-u_[iu];
  const auto q=(u-u_[iu])/h,q2=q*q,q3=q2*q;
  const std::array<CJet,4> wu{1-3*q2+2*q3,h*(q-2*q2+q3),3*q2-2*q3,h*(q3-q2)};
  const auto wv=lagrange(v,v_);std::vector<CJet> wz;std::size_t first_z=0;
  if(!extend_metals_ || z.value<=z_[3]) {
    wz=lagrange(z,std::span<const double>(z_).first(extend_metals_?4:z_.size()));
  }else {
    const auto iz=interp::locate(z_,z.value);first_z=iz-3;
    const auto qz=(z-z_[iz])/(z_[iz+1]-z_[iz]);
    const auto& polynomial=metal_extensions_[iz-3];wz.resize(5);
    for(std::size_t k=0;k<5;++k) {
      wz[k]=polynomial[k][5];
      for(int n=4;n>=0;--n)wz[k]=wz[k]*qz+polynomial[k][n];
    }
  }
  // Use nearby source compositions at low Z. The quintic blend returns to
  // the original cubic with continuous first and second derivatives. It acts
  // on the potential weights, so all thermal and composition responses use
  // the same free energy. Exact ideal mixing is still restored separately.
  const std::size_t join_lo=low_metal_interpolation_==LowMetalInterpolation::quadratic_local?2:1;
  const std::size_t join_hi=join_lo+1;
  if(low_metal_interpolation_!=LowMetalInterpolation::cubic && z.value<z_[join_hi]) {
    auto low=lagrange(z,std::span<const double>(z_).first(3));
    if(z.value<=z_[join_lo])wz=std::move(low);
    else {
      const auto t=(z-z_[join_lo])/(z_[join_hi]-z_[join_lo]);
      const auto s=(z_[join_hi]-z)/(z_[join_hi]-z_[join_lo]);
      const auto blend=t.value<=.5?t*t*t*(10+t*(-15+6*t))
                                  :1-s*s*s*(10+s*(-15+6*s));
      for(std::size_t i=0;i<wz.size();++i)
        wz[i]=(i<3?low[i]:CJet{})*(1-blend)+wz[i]*blend;
    }
  }
  Weights out;
  for(std::size_t iz=0;iz<wz.size();++iz)for(std::size_t iv=0;iv<v_.size();++iv)
    for(std::size_t side=0;side<2;++side)for(std::size_t slope=0;slope<2;++slope) {
      const auto w=wz[iz]*wv[iv]*wu[2*side+slope];
      // A plane whose weight is exactly zero in every REQUESTED channel adds exactly zero to every
      // accumulated sum, so its table is not consulted for any value here. Emitting it anyway still
      // subjects the query to its density support, because mixed_composition_jets checks supported_q
      // for every plane in the span. That turns a masked cell in a plane the mixture does not use into
      // a hard domain limit. Lagrange weights vanish exactly on their own node, so this is not a rare
      // case: a star whose metal mass sits on a metals-axis node carries three such planes at all
      // times. Channels above the requested count are never read, so they cannot keep a plane alive.
      bool contributes=w.value!=0;
      if(channels>1)for(std::size_t k=0;k<3;++k)contributes|=w.d[k]!=0;
      if(channels>4)for(std::size_t k=0;k<3;++k)for(std::size_t l=k;l<3;++l)contributes|=w.h[k][l]!=0;
      if(!contributes)continue;
      auto& item=out.tables[out.count++];
      item.table=(slope?slopes_:tables_)[index(first_z+iz,iu+side,iv)].get();item.weight[0]=w.value;
      if(channels>1)for(std::size_t k=0;k<3;++k)item.weight[1+k]=w.d[k];
      if(channels>4)for(std::size_t k=0;k<3;++k)for(std::size_t l=k;l<3;++l)item.weight[second_channel(k,l)]=w.h[k][l];
    }
  return out;
}
std::array<HelmholtzJet,10> VariableMetalHelmholtzEos::jets(double T,double rho,const Composition& c,std::size_t channels) const {
  if(!(std::isfinite(T)&&T>0&&std::isfinite(rho)&&rho>0))throw std::domain_error("variable EOS: invalid thermal state");
  // Neighboring faces and heat/force queries often revisit the same material
  // state. Reuse only exact inputs, with separate derivative requests. The
  // thread-local storage is bounded and never retains the source tables.
  struct Entry {
    bool valid{};std::shared_ptr<const char> owner;std::size_t channels{};double T{},rho{};
    Composition composition;std::array<HelmholtzJet,10> value;
  };
  // Direct-mapped by a hash of the exact input bits; a hit still compares
  // every bit, so results are identical to recomputation.
  static constexpr std::size_t slots=4096;
  // Entries hold their owner's identity, so an address cannot be reused while
  // an entry still refers to it.
  struct Cache {std::array<std::vector<Entry>,3> entries;};
  thread_local Cache cache;
  if(cache.entries[0].empty())for(auto& bank:cache.entries)bank.assign(slots,Entry{});
  const char* owner=jet_cache_identity_.get();
  const std::size_t bank=channels==1?0:(channels==4?1:2);
  using FractionBits=std::array<std::uint64_t,NSPEC>;
  const auto bits=std::bit_cast<FractionBits>(c.X);
  std::uint64_t h=std::bit_cast<std::uint64_t>(T)*0x9E3779B97F4A7C15ull^std::bit_cast<std::uint64_t>(rho);
  for(auto b:bits)h=(h^b)*0xBF58476D1CE4E5B9ull;
  h^=h>>31;
  auto& entry=cache.entries[bank][h&(slots-1)];
  if(entry.valid && entry.owner.get()==owner && entry.channels==channels && entry.composition==c
      && std::bit_cast<FractionBits>(entry.composition.X)==bits
      && std::bit_cast<std::uint64_t>(entry.T)==std::bit_cast<std::uint64_t>(T)
      && std::bit_cast<std::uint64_t>(entry.rho)==std::bit_cast<std::uint64_t>(rho))return entry.value;
  if(enriched_core_)enriched_core_validate(T,rho,c,*enriched_core_);
  auto result=enriched_core_?cold_helium_joined_jets(
      [this](double t,double r,const Composition& x,std::size_t n){return joined_source_jets(t,r,x,n);},
      T,rho,c,channels,*enriched_core_):joined_source_jets(T,rho,c,channels);
  // Metal-group feedback: add the inert-group-minus-pattern Helmholtz difference once (the fixed-pattern
  // components above are unchanged; changing their moments as well would double count). No-op without shares.
  if(c.inert_group_shares) {
    MetalGroupPotentialOptions po;po.liquid_continuation_gamma=cold_helium_?cold_helium_->liquid_continuation_gamma:0.;
    const auto d=inert_group_eos_correction(T,rho,c,channels,po);
    for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)result[k][i][j]+=d[k][i][j];
  }
  entry={true,jet_cache_identity_,channels,T,rho,c,result};
  return result;
}
std::array<HelmholtzJet,10> VariableMetalHelmholtzEos::joined_source_jets(double T,double rho,const Composition& c,std::size_t channels) const {
  return cold_helium_?cold_helium_joined_jets(
      [this](double t,double r,const Composition& x,std::size_t n){return source_jets(t,r,x,n);},
      T,rho,c,channels,*cold_helium_):source_jets(T,rho,c,channels);
}
std::array<HelmholtzJet,10> VariableMetalHelmholtzEos::source_jets(double T,double rho,const Composition& c,std::size_t channels) const {
  if(cold_helium_ && cold_helium_->hydrogen_layer)
    return hydrogen_layer_jets(
        [this](double t,double r,const Composition& x,std::size_t n){return transition_source_jets(t,r,x,n);},
        T,rho,c,channels,*cold_helium_);
  return transition_source_jets(T,rho,c,channels);
}
std::array<HelmholtzJet,10> VariableMetalHelmholtzEos::transition_source_jets(double T,double rho,const Composition& c,std::size_t channels) const {
  if(cold_helium_ && cold_helium_->dense_transition)
    return dense_hhe_transition_jets(
        [this](double t,double r,const Composition& x,std::size_t n){return raw_source_jets(t,r,x,n);},
        T,rho,c,channels,*cold_helium_);
  return raw_source_jets(T,rho,c,channels);
}
std::array<HelmholtzJet,10> VariableMetalHelmholtzEos::raw_source_jets(double T,double rho,const Composition& c,std::size_t channels) const {
  const double cold_fraction=cold_?cold_weight(T,rho):0;
  // Validate the original composition contract even where the original
  // thermal source is not evaluated.
  const bool mapped=isotope_interpolation_==IsotopeInterpolation::number_density;
  const auto w=weights(c,channels,mapped);std::array<HelmholtzJet,10> result{};
  if(cold_fraction<1)result=mapped?isotope_mapped_jets(T,rho,c,channels,w):
      HelmholtzTableEos::mixed_composition_jets(T,rho,
          std::span<const WeightedTable>(w.tables).first(w.count),channels);
  if(cold_fraction>0)result=cold_join(T,rho,c,channels,*cold_,result);
  if(ionic_model_==IonicModel::pc13) {
    const auto correction=dense_ionic_correction(T,rho,c);
    for(std::size_t k=0;k<channels;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
      result[k][i][j]+=correction[k][i][j];
  }
  if(quantum_ions_) {
    const auto correction=ion_quantum_liquid_jets(T,rho,c,channels);
    for(std::size_t k=0;k<channels;++k) {
      const unsigned order=k==0?0:(k<4?1:2);
      for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j+order<=3;++j)
        result[k][i][j]+=correction[k][i][j];
    }
  }
  return result;
}
std::array<HelmholtzJet,10> VariableMetalHelmholtzEos::isotope_mapped_jets(
    double T,double rho,const Composition& c,std::size_t channels,const Weights& weights_here) const {
  const double f=1+c.X[1]/3;
  const auto b=HelmholtzTableEos::mixed_composition_jets(T,rho*f,
      std::span<const WeightedTable>(weights_here.tables).first(weights_here.count),channels);
  std::array<HelmholtzJet,10> out{};
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[0][i][j]=f*b[0][i][j];
  if(channels>1)for(std::size_t a=0;a<3;++a) {
    const double fa=a==1?1./3:0,la=fa/f;
    for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j)
      out[1+a][i][j]=f*(b[1+a][i][j]+la*b[0][i][j+1])+fa*b[0][i][j];
  }
  if(channels>4)for(std::size_t a=0;a<3;++a)for(std::size_t d=a;d<3;++d) {
    const double fa=a==1?1./3:0,fd=d==1?1./3:0;
    const double la=fa/f,ld=fd/f,lad=-la*ld;
    const auto k=second_channel(a,d);
    for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j)
      out[k][i][j]=f*(b[k][i][j]+ld*b[1+a][i][j+1]+la*b[1+d][i][j+1]
          +la*ld*b[0][i][j+2]+lad*b[0][i][j+1])
          +fa*(b[1+d][i][j]+ld*b[0][i][j+1])
          +fd*(b[1+a][i][j]+la*b[0][i][j+1]);
  }
  // The mapped tables subtract source ionic mixing. Restore its change of
  // number normalization, leaving full_mixing(c) to the existing callers.
  const auto X=CJet::variable(c.X[0],0),Y=CJet::variable(c.X[1],1),Z=CJet::variable(c.Z(),2);
  const auto F=1+Y/3;
  CJet logarithm(std::log(F.value));
  for(std::size_t a=0;a<3;++a) {
    logarithm.d[a]=F.d[a]/F.value;
    for(std::size_t d=0;d<3;++d)
      logarithm.h[a][d]=F.h[a][d]/F.value-F.d[a]*F.d[d]/(F.value*F.value);
  }
  double metal_number=0;
  for(const auto& m:gs98_metals)if(!potassium(m))metal_number+=m.fraction/m.mass_number;
  const auto number=X+Y/3+(1-X-Y-Z)/4+Z*metal_number;
  const auto correction=(-constants::R_gas)*number*logarithm;
  out[0][0][0]+=correction.value;
  if(channels>1)for(std::size_t a=0;a<3;++a)out[1+a][0][0]+=correction.d[a];
  if(channels>4)for(std::size_t a=0;a<3;++a)for(std::size_t d=a;d<3;++d)
    out[second_channel(a,d)][0][0]+=correction.h[a][d];
  return out;
}
void VariableMetalHelmholtzEos::validate_composition_domain(double T,double rho,const Composition& c) const {
  if(!(std::isfinite(T) && T>0 && std::isfinite(rho) && rho>0))
    throw std::domain_error("variable EOS: invalid reuse state");
  if(cold_ && cold_weight(T,rho)>0){(void)helmholtz_response(T,rho,jets(T,rho,c,10)[0]);return;}
  if(enriched_core_) {
    const auto& o=*enriched_core_;
    const double w=cold_helium_join_weight(T,rho,c,o);
    if(w>0) {
      enriched_core_validate(T,rho,c,o);
      validate_joined_source_domain(o.join_cold,rho,c);
      validate_joined_source_domain(o.join_hot,rho,c);
      if(o.alignment_entropy_fade>0 && T<o.join_cold) {
        validate_joined_source_domain(o.join_cold,o.density_join_full,c);
        validate_joined_source_domain(o.join_hot,o.density_join_full,c);
      }
      if(w<1)validate_joined_source_domain(T,rho,c);
      return;
    }
  }
  validate_joined_source_domain(T,rho,c);
}
void VariableMetalHelmholtzEos::validate_joined_source_domain(double T,double rho,const Composition& c) const {
  // Cold He join: the base limits, and source support wherever the join reads the table (both anchors, and T
  // itself while the weight is fractional), without building the potential.
  if(cold_helium_) {
    const double w=cold_helium_join_weight(T,rho,c,*cold_helium_);
    if(w>0) {
      cold_helium_validate(T,rho,c,*cold_helium_);
      validate_source_domain(cold_helium_->join_cold,rho,c);validate_source_domain(cold_helium_->join_hot,rho,c);
      if(w<1)validate_source_domain(T,rho,c);
      return;
    }
  }
  validate_source_domain(T,rho,c);
}
void VariableMetalHelmholtzEos::validate_source_domain(double T,double rho,const Composition& c) const {
  if(cold_helium_ && cold_helium_->hydrogen_layer) {
    const double w=hydrogen_layer_weight(T,rho,*cold_helium_);
    if(w>0) {
      hydrogen_layer_validate(T,rho,c,*cold_helium_);
      validate_transition_source_domain(cold_helium_->hydrogen_layer_cold,rho,c);
      validate_transition_source_domain(cold_helium_->hydrogen_layer_hot,rho,c);
      if(w<1)validate_transition_source_domain(T,rho,c);
      return;
    }
  }
  validate_transition_source_domain(T,rho,c);
}
void VariableMetalHelmholtzEos::validate_transition_source_domain(double T,double rho,const Composition& c) const {
  if(cold_helium_ && cold_helium_->dense_transition) {
    const double w=dense_hhe_transition_weight(T,rho);
    if(w>0) {
      dense_hhe_transition_validate(T,rho,c,*cold_helium_);
      validate_raw_source_domain(2e5,rho,c);validate_raw_source_domain(3e5,rho,c);
      if(w<1)validate_raw_source_domain(T,rho,c);
      return;
    }
  }
  validate_raw_source_domain(T,rho,c);
}
void VariableMetalHelmholtzEos::validate_raw_source_domain(double T,double rho,const Composition& c) const {
  if(quantum_ions_)validate_ion_quantum_liquid(T,rho,c,1);
  const bool mapped=isotope_interpolation_==IsotopeInterpolation::number_density;
  const auto w=weights(c,10,mapped);
  const double source_rho=rho*(mapped?1+c.X[1]/3:1);
  const double t=std::log(T),q=std::log(source_rho)-1.5*(t-6*std::log(10.));
  for(std::size_t i=0;i<w.count;++i) {
    const auto& p=*w.tables[i].table;
    if(t<p.t_.front() || t>p.t_.back() || q<p.q_.front() || q>p.q_.back())
      throw std::domain_error("variable EOS: reuse state outside table");
    const auto iq=interp::locate(p.q_,q);
    if(!p.supported_cell(interp::locate(p.t_,t),iq)) {
      std::ostringstream message;
      message<<std::setprecision(4)<<"variable EOS: masked composition support at T="
        <<T<<", rho="<<rho<<", X="<<c.X[0]<<", Y3="<<c.X[1]<<", Z="<<c.Z();
      throw std::domain_error(message.str());
    }
  }
}
std::optional<Eos::DensityRange> VariableMetalHelmholtzEos::density_range(double T,const Composition& c) const {
  return density_range_impl(T,c,{});
}
std::optional<Eos::DensityRange> VariableMetalHelmholtzEos::density_range_near(double T,const Composition& c,double rho) const {
  return density_range_impl(T,c,rho);
}
std::optional<Eos::DensityRange> VariableMetalHelmholtzEos::density_range_impl(double T,const Composition& c,std::optional<double> rho) const {
  const bool mapped=isotope_interpolation_==IsotopeInterpolation::number_density;
  const double f=mapped?1+c.X[1]/3:1;
  const auto w=weights(c,1,mapped);DensityRange result{0,std::numeric_limits<double>::infinity()};
  const auto raw_range=[&](double t,std::optional<double> guess) {
    DensityRange d{0,std::numeric_limits<double>::infinity()};
    for(std::size_t i=0;i<w.count;++i) {
      const auto r=guess?w.tables[i].table->material_density_range_near(t,*guess*f):w.tables[i].table->material_density_range(t);
      d.min=std::max(d.min,r.min/f);d.max=std::min(d.max,r.max/f);
    }
    return d;
  };
  const auto transition_range=[&](double t,std::optional<double> guess) {
    if(!cold_helium_ || !cold_helium_->dense_transition || t>=3e5 || !guess || *guess<=300.)
      return raw_range(t,guess);
    dense_hhe_transition_validate(t,*guess,c,*cold_helium_);
    const auto a=raw_range(2e5,guess),b=raw_range(3e5,guess);
    DensityRange d{std::max({300.,a.min,b.min}),std::min({6e3,a.max,b.max})};
    if(t<=2e5 && *guess>=600.) {
      d.min=std::max(d.min,600.);
      // Join the cold component only to the connected supported table interval below it.
      // A masked interval below 600 remains a boundary; it is never crossed by an inversion.
      try {
        const auto r=raw_range(t,600.);
        if(r.max>=600.)d.min=std::max(a.min,b.min)<=300.?r.min:std::max({a.min,b.min,r.min});
      } catch(const std::domain_error&) { }
    } else {
      const auto r=raw_range(t,guess);d.min=std::max(d.min,r.min);d.max=std::min(d.max,r.max);
      if(std::max(a.min,b.min)<=300.)d.min=r.min;
      if(t<=2e5 && r.max>=600.)d.max=std::min({6e3,a.max,b.max});
    }
    return d;
  };
  // The cold H-layer continuation: the analytic liquid needs the source only at its anchors; a masked
  // table interval below rho_full remains a boundary, as in the dense transition.
  const auto source_range=[&](double t,std::optional<double> guess) {
    if(!cold_helium_ || !cold_helium_->hydrogen_layer || !guess || hydrogen_layer_weight(t,*guess,*cold_helium_)==0)
      return transition_range(t,guess);
    const auto& o=*cold_helium_;
    hydrogen_layer_validate(t,*guess,c,o);
    const auto a=transition_range(o.hydrogen_layer_cold,guess),b=transition_range(o.hydrogen_layer_hot,guess);
    DensityRange d{std::max({o.hydrogen_layer_rho_zero,a.min,b.min}),std::min({6e3,a.max,b.max})};
    if(t<=o.hydrogen_layer_cold && *guess>=o.hydrogen_layer_rho_full) {
      d.min=std::max(d.min,o.hydrogen_layer_rho_full);
      try {
        const auto r=transition_range(t,o.hydrogen_layer_rho_full);
        if(r.max>=o.hydrogen_layer_rho_full)d.min=std::max({a.min,b.min,r.min,o.hydrogen_layer_rho_zero});
      } catch(const std::domain_error&) { }
    } else {
      const auto r=transition_range(t,guess);d.min=std::max(d.min,r.min);d.max=std::min(d.max,r.max);
    }
    return d;
  };
  // The dilute source, density overlap and dense source form separate pieces.
  // Join only touching supported intervals; a masked gap must not become an
  // admissible pressure-inversion bracket.
  const auto joined_range=[&](double temperature,std::optional<double> near,const ColdHeliumOptions& o,const auto& source) {
    if(cold_helium_join_weight(temperature,o.density_join_full,c,o)==0)return source(temperature,near);
    DensityRange joined{0,std::numeric_limits<double>::infinity()};
    const double boundary[2]={o.minimum_density,o.density_join_full};
    const double thermal_weight=cold_helium_join_weight(temperature,o.density_join_full,c,o);
    const auto piece=[&](int part,std::optional<double> guess) {
      DensityRange d{part==0?0:boundary[part-1],part==2?std::numeric_limits<double>::infinity():boundary[part]};
      auto intersect=[&](double t) {const auto r=source(t,guess);
        d.min=std::max(d.min,r.min);d.max=std::min(d.max,r.max);};
      if(part>0){intersect(o.join_cold);intersect(o.join_hot);}
      if(part<2||thermal_weight<1)intersect(temperature);
      if(d.min>=d.max)throw std::domain_error("variable EOS: empty cold He join density overlap");
      return d;
    };
    const int part=near?(*near<=boundary[0]?0:(*near<boundary[1]?1:2)):2;
    joined=piece(part,near);
    for(int p=part-1;p>=0;--p) {
      if(joined.min>boundary[p])break;
      try{const auto r=piece(p,std::nextafter(boundary[p],0.));
        if(r.max<joined.min)break;
        joined.min=r.min;
      }catch(const std::domain_error&){break;}
    }
    for(int p=part+1;p<=2;++p) {
      if(joined.max<boundary[p-1])break;
      try{const auto r=piece(p,std::nextafter(boundary[p-1],std::numeric_limits<double>::infinity()));
        if(r.min>joined.max)break;
        joined.max=r.max;
      }catch(const std::domain_error&){break;}
    }
    return joined;
  };
  const auto ordinary_range=[&](double t,std::optional<double> near) {
    return cold_helium_?joined_range(t,near,*cold_helium_,source_range):source_range(t,near);
  };
  if(enriched_core_ && cold_helium_join_weight(T,enriched_core_->density_join_full,c,*enriched_core_)>0) {
    if(T<enriched_core_temperature_floor(*enriched_core_)) {
      // The warm-only core does not remove a valid dilute-envelope branch.
      if(rho && *rho>enriched_core_->minimum_density)
        throw std::domain_error(enriched_core_->separated_core_phase?
            "variable EOS: separated enriched core requires T >= 0.1 MK":
            "variable EOS: enriched-core liquid approximation requires T >= 0.8 MK");
      auto dilute=ordinary_range(T,rho);
      dilute.max=std::min(dilute.max,enriched_core_->minimum_density);
      if(dilute.min>=dilute.max)throw std::domain_error("variable EOS: no supported dilute interval below warm core");
      return dilute;
    }
    auto range=joined_range(T,rho,*enriched_core_,ordinary_range);
    if(enriched_core_->separated_core_phase)range.max=std::min(range.max,6e4);
    if(range.min>=range.max)throw std::domain_error("variable EOS: no assessed enriched-core density interval");
    return range;
  }
  if(cold_helium_ && cold_helium_join_weight(T,cold_helium_->density_join_full,c,*cold_helium_)>0)
    return ordinary_range(T,rho);
  result=source_range(T,rho);
  if(cold_ && T<cold_zero_temperature && result.max>cold_density_start){
    if(T<cold_->minimum_temperature()||c.Z()>.04)result.max=cold_density_start;
    else {
      const auto domain=cold_->density_range(T,c.X[0],c.X[1]);
      if(domain.min>cold_density_start)result.max=std::min(result.max,cold_density_start);
      else if(T<=cold_full_temperature && result.max>=cold_density_complete)result.max=domain.max;
      else result.max=std::min(result.max,domain.max);
    }
  }
  if(result.min>=result.max)throw std::domain_error("variable EOS: empty source density overlap");
  return result;
}
} // namespace ember

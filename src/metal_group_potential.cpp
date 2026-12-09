#include "ember/ion_phase.hpp"
#include "ember/metal_group_potential.hpp"
#include "ember/cold_helium_base.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/eos_component.hpp"
#include "ember/composition.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/constants.hpp"
#include <atomic>
#include <mutex>
#include <bit>
#include <cstdint>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ember {
namespace {
using K=detail::Taylor3<2>;
namespace io=detail::ioffe;
[[noreturn]] void fail(const char* m){throw std::domain_error(std::string("metal group potential: ")+m);}
HelmholtzJet to_jet(const K& f,double scale){HelmholtzJet o{};for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)o[i][j]=scale*f.derivative({i,j});return o;}
// Ideal Fermi-Dirac electrons per unit electron fraction (F/T per gram at Ye=1 and the same n_e), from E, S, P and
// their exact first and second derivatives: d(F/T)/dln rho = P/(rho T), d(F/T)/dln T = -E/T.
HelmholtzJet ideal_electrons(double T,double ne) {
  Composition h{};h.basis=AbundanceBasis::baryon_mass;h.metal_inventory=MetalInventory::gs98;h.X[0]=1;
  const double rho=ne/(h.mu_elec_inv()*constants::NA);
  const auto e=ElectronGas().eval_with_derivatives(T,rho,h);
  const double p=e.P/(rho*T);   // P/(rho T)
  const double pT=e.dP_dlnT/(rho*T)-p,pR=e.dP_dlnRho/(rho*T)-p;
  const double pTT=e.d2P_dlnT2/(rho*T)-2*e.dP_dlnT/(rho*T)+p,pTR=e.d2P_dlnTdlnRho/(rho*T)-e.dP_dlnRho/(rho*T)-pT;
  const double pRR=e.d2P_dlnRho2/(rho*T)-2*e.dP_dlnRho/(rho*T)+p;
  const double u=-e.E/T,uT=-e.dE_dlnT/T+e.E/T,uTT=-e.d2E_dlnT2/T+2*e.dE_dlnT/T-e.E/T;
  HelmholtzJet j{};
  j[0][0]=e.E/T-e.S;j[1][0]=u;j[0][1]=p;
  j[2][0]=uT;j[1][1]=pT;j[0][2]=pR;
  j[3][0]=uTT;j[2][1]=pTT;j[1][2]=pTR;j[0][3]=pRR;
  return j;
}
}  // namespace

MetalGroupCorrection linear_mixing_potential(double T,double rho,const std::vector<LinearMixingSpecies>& sp,
    const std::vector<double>& x,const std::vector<std::vector<double>>& M,const MetalGroupPotentialOptions& o) {
  if(!(std::isfinite(T)&&T>0&&std::isfinite(rho)&&rho>0))fail("invalid state");
  if(sp.size()!=x.size()||M.size()!=x.size())fail("inconsistent species arrays");
  const std::size_t V=M.empty()?0:M[0].size();
  double Ye=0;for(std::size_t s=0;s<sp.size();++s){if(!(x[s]>=0))fail("negative fraction");Ye+=x[s]*sp[s].charge/sp[s].mass_number;}
  if(!(Ye>0))fail("no electrons");
  const double ne=rho*Ye/constants::amu,lnT=std::log(T),lnn=std::log(ne);
  const K lt=K::variable(lnT,0),ln=K::variable(lnn,1);
  // Electrons per unit electron fraction: exact FD ideal part plus EXCOR7 exchange-correlation (as the dense core).
  auto e=ideal_electrons(T,ne);
  {const K rs=exp((std::log(3/(4*M_PI))-ln)/3)/io::bohr;
   const auto xc=to_jet(io::excor7(rs,io::hartree_k/rs*exp(-lt)),constants::R_gas);
   for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)e[i][j]+=xc[i][j];}
  // Species jets at common n_e.
  std::vector<HelmholtzJet> phi(sp.size());
  for(std::size_t s=0;s<sp.size();++s){
    const double A=sp[s].mass_number,Zs=sp[s].charge;
    const auto p=io::plasma(lt,ln,A,Zs);
    const K f=io::ideal_ion(p)+io::fition9_continued(p.gami,o.liquid_continuation_gamma)+io::fscr_liquid(p);
    const auto ion=to_jet(f,constants::R_gas/A);
    const auto q=detail::bc22_liquid_quantum_per_mass(lnT,lnn,A,Zs);
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)phi[s][i][j]=ion[i][j]+q[i][j]+Zs/A*e[i][j];
  }
  MetalGroupCorrection out;HelmholtzJet& F=out.value;
  for(std::size_t s=0;s<sp.size();++s)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)F[i][j]+=x[s]*phi[s][i][j];
  // EOS ideal-mixing convention: R sum n ln n, n = X/A (thermal-independent).
  for(std::size_t s=0;s<sp.size();++s)if(sp[s].mixing&&x[s]>0){const double n=x[s]/sp[s].mass_number;F[0][0]+=constants::R_gas*n*std::log(n);}
  // Composition channels by the exact chain rule at common n_e (linear in the fractions except through n_e).
  std::vector<HelmholtzJet> Av(V);std::vector<double> Bv(V,0.),mix(V,0.);
  for(std::size_t v=0;v<V;++v)for(std::size_t s=0;s<sp.size();++s){
    const double m=M[s][v];if(m==0)continue;
    for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)Av[v][i][j]+=m*phi[s][i][j];
    Bv[v]+=m*sp[s].charge/sp[s].mass_number/Ye;
    if(sp[s].mixing){if(!(x[s]>0))fail("composition derivative of an absent mixing species");
      mix[v]+=m*constants::R_gas/sp[s].mass_number*(std::log(x[s]/sp[s].mass_number)+1);}
  }
  out.gradient.resize(V);out.hessian.assign(V,std::vector<std::array<std::array<double,2>,2>>(V));
  for(std::size_t v=0;v<V;++v){
    for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j)out.gradient[v][i][j]=Av[v][i][j]+Bv[v]*F[i][j+1];
    out.gradient[v][0][0]+=mix[v];
  }
  for(std::size_t v=0;v<V;++v)for(std::size_t w=0;w<V;++w){
    double mh=0;for(std::size_t s=0;s<sp.size();++s)if(sp[s].mixing&&M[s][v]!=0&&M[s][w]!=0)
      mh+=M[s][v]*M[s][w]*constants::R_gas/(sp[s].mass_number*x[s]);
    for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j)
      out.hessian[v][w][i][j]=Bv[v]*Av[w][i][j+1]+Bv[w]*Av[v][i][j+1]+Bv[v]*Bv[w]*(F[i][j+2]-F[i][j+1]);
    out.hessian[v][w][0][0]+=mh;
  }
  return out;
}

MetalGroupCorrection metal_group_free_energy_correction(double T,double rho,const MetalGroupState& st,
    const MetalGroupDefinition& def,const MetalGroupPotentialOptions& o) {
  const std::size_t G=def.groups.size();
  if(st.Zg.size()!=G||G==0)fail("group fractions do not match the definition");
  double Z=0;for(double z:st.Zg){if(!(z>0))fail("group fractions must be positive");Z+=z;}
  const double He4=1-st.X-st.Y3-Z;if(!(He4>0)||st.X<0||st.Y3<0)fail("invalid light-element fractions");
  const std::size_t V=2+G;
  auto light=[&](std::vector<LinearMixingSpecies>& sp,std::vector<double>& x,std::vector<std::vector<double>>& M){
    // Absent H or He3: no species and an undefined composition channel (no floor, no manufactured fuel).
    if(st.X>0){sp.push_back({1,1});x.push_back(st.X);std::vector<double> m(V,0.);m[0]=1;M.push_back(m);}
    if(st.Y3>0){sp.push_back({3,2});x.push_back(st.Y3);std::vector<double> m(V,0.);m[1]=1;M.push_back(m);}
    sp.push_back({4,2});x.push_back(He4);std::vector<double> m(V,-1.);M.push_back(m);
  };
  auto potassium=[](double A,double Zc){return Zc==19&&A==39;};
  // Group species.
  std::vector<LinearMixingSpecies> sg;std::vector<double> xg;std::vector<std::vector<double>> Mg;light(sg,xg,Mg);
  for(std::size_t a=0;a<G;++a)for(const auto& s:def.groups[a]){
    sg.push_back({s.mass_number,s.charge,!potassium(s.mass_number,s.charge)});xg.push_back(st.Zg[a]*s.weight);
    std::vector<double> m(V,0.);m[2+a]=s.weight;Mg.push_back(m);}
  // GS98 pattern at the same total Z (every group variable adds pattern metal).
  std::vector<LinearMixingSpecies> sp;std::vector<double> xp;std::vector<std::vector<double>> Mp;light(sp,xp,Mp);
  for(const auto& m:gs98_metals){
    sp.push_back({m.mass_number,m.charge,!potassium(m.mass_number,m.charge)});xp.push_back(Z*m.fraction);
    std::vector<double> mm(V,0.);for(std::size_t a=0;a<G;++a)mm[2+a]=m.fraction;Mp.push_back(mm);}
  const auto g=linear_mixing_potential(T,rho,sg,xg,Mg,o),p=linear_mixing_potential(T,rho,sp,xp,Mp,o);
  MetalGroupCorrection d;d.defined.assign(V,true);d.defined[0]=st.X>0;d.defined[1]=st.Y3>0;
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)d.value[i][j]=g.value[i][j]-p.value[i][j];
  d.gradient.resize(V);d.hessian.assign(V,std::vector<std::array<std::array<double,2>,2>>(V));
  for(std::size_t v=0;v<V;++v){
    for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j)
      d.gradient[v][i][j]=d.defined[v]?g.gradient[v][i][j]-p.gradient[v][i][j]:std::numeric_limits<double>::quiet_NaN();
    for(std::size_t w=0;w<V;++w)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j)
      d.hessian[v][w][i][j]=d.defined[v]&&d.defined[w]?g.hessian[v][w][i][j]-p.hessian[v][w][i][j]:std::numeric_limits<double>::quiet_NaN();
  }
  return d;
}
MetalGroupDefinition ledger_metal_groups(const Composition& c,std::vector<double>& Zg,double pb_over_Z,double pb_charge) {
  if(!c.cn_molality||c.cn_mass_convention!=CNMassConvention::explicit_metal_mass||c.metal_inventory!=MetalInventory::gs98)
    fail("ledger groups require GS98 material with an explicit-mass CN ledger");
  const auto& y=*c.cn_molality;const double Z=c.Z(),mC=12*y[0]+13*y[1],mN=14*y[2],inert=Z-mC-mN;
  if(!(y[0]>0&&y[2]>0&&y[1]>=0&&inert>0))fail("invalid CN ledger or inert metal mass");
  MetalGroupDefinition def;Zg.clear();
  def.groups.push_back(y[1]>0?std::vector<MetalGroupSpecies>{{12,6,12*y[0]/mC},{13,6,13*y[1]/mC}}:std::vector<MetalGroupSpecies>{{12,6,1}});Zg.push_back(mC);
  def.groups.push_back({{14,7,1}});Zg.push_back(mN);
  double rest=0;for(std::size_t k=2;k<gs98_metals.size();++k)rest+=gs98_metals[k].fraction;   // non-C/N GS98 fraction
  auto single=[&](std::size_t k){const auto& m=gs98_metals[k];def.groups.push_back({{m.mass_number,m.charge,1}});Zg.push_back(inert*m.fraction/rest);};
  single(2);single(3);single(17);   // O, Ne, Fe
  std::vector<MetalGroupSpecies> R;double fr=0;
  for(std::size_t k=4;k<gs98_metals.size();++k)if(k!=17)fr+=gs98_metals[k].fraction;
  for(std::size_t k=4;k<gs98_metals.size();++k)if(k!=17)R.push_back({gs98_metals[k].mass_number,gs98_metals[k].charge,gs98_metals[k].fraction/fr});
  def.groups.push_back(R);Zg.push_back(inert*fr/rest);
  if(pb_over_Z>0){const double pb=pb_over_Z*Z;if(!(pb<Zg.back()))fail("Pb exceeds the residual group");
    Zg.back()-=pb;def.first_trace=def.groups.size();def.groups.push_back({{207.3,pb_charge,1}});Zg.push_back(pb);}
  return def;
}
void metal_group_correction_domain(double T,double rho,const Composition& c,const ColdHeliumOptions& o) {
  try{cold_helium_validate(T,rho,c,o);}
  catch(const std::exception& e){throw std::domain_error(std::string("metal group potential: outside the supported dense liquid domain: ")+e.what());}
}

namespace {
// Group side of metal_group_free_energy_correction alone (light species + group species at common n_e).
MetalGroupCorrection group_side_potential(double T,double rho,const MetalGroupState& st,const MetalGroupDefinition& def,
    const MetalGroupPotentialOptions& o) {
  const std::size_t G=def.groups.size();
  if(st.Zg.size()!=G||G==0)fail("group fractions do not match the definition");
  double Z=0;for(double z:st.Zg){if(!(z>0))fail("group fractions must be positive");Z+=z;}
  const double He4=1-st.X-st.Y3-Z;if(!(He4>0)||st.X<0||st.Y3<0)fail("invalid light-element fractions");
  const std::size_t V=2+G;
  std::vector<LinearMixingSpecies> sg;std::vector<double> xg;std::vector<std::vector<double>> Mg;
  if(st.X>0){sg.push_back({1,1});xg.push_back(st.X);std::vector<double> m(V,0.);m[0]=1;Mg.push_back(m);}
  if(st.Y3>0){sg.push_back({3,2});xg.push_back(st.Y3);std::vector<double> m(V,0.);m[1]=1;Mg.push_back(m);}
  {sg.push_back({4,2});xg.push_back(He4);std::vector<double> m(V,-1.);Mg.push_back(m);}
  for(std::size_t a=0;a<G;++a)for(const auto& s:def.groups[a]){
    sg.push_back({s.mass_number,s.charge,!(s.charge==19&&s.mass_number==39)});xg.push_back(st.Zg[a]*s.weight);
    std::vector<double> m(V,0.);m[2+a]=s.weight;Mg.push_back(m);}
  auto g=linear_mixing_potential(T,rho,sg,xg,Mg,o);
  g.defined.assign(V,true);g.defined[0]=st.X>0;g.defined[1]=st.Y3>0;
  return g;
}
}
static std::array<HelmholtzJet,10> exact_inert_group_eos_correction(double T,double rho,const Composition& c,std::size_t channels,
    const MetalGroupPotentialOptions& o,double minimum_inert) {
  std::array<HelmholtzJet,10> out{};
  if(!c.inert_group_shares||!c.cn_molality||c.cn_mass_convention!=CNMassConvention::explicit_metal_mass
      ||c.metal_inventory!=MetalInventory::gs98)return out;
  if(channels!=1&&channels!=4&&channels!=10)fail("invalid channel count");
  const auto& y=*c.cn_molality;const double inert=c.Z()-(12*y[0]+13*y[1])-14*y[2];
  if(!(inert>=minimum_inert))return out;
  const auto& f=*c.inert_group_shares;
  double rest=0;for(std::size_t k=2;k<gs98_metals.size();++k)rest+=gs98_metals[k].fraction;
  double fr_=0;for(std::size_t k=4;k<gs98_metals.size();++k)if(k!=17)fr_+=gs98_metals[k].fraction;
  const std::array<double,4> p{gs98_metals[2].fraction/rest,gs98_metals[3].fraction/rest,gs98_metals[17].fraction/rest,fr_/rest};
  for(double v:f)if(!(v>0)||!std::isfinite(v))fail("inert group shares must be positive");
  static const auto def=[] {
    MetalGroupSpec spec;spec.groups={{0},{1},{2},{3},{17},{}};
    for(std::size_t k=4;k<gs98_metals.size();++k)if(k!=17)spec.groups.back().push_back(k);
    std::vector<double> fractions;
    return metal_group_definition(spec,1.,fractions);
  }();
  std::vector<double> Za(6),Zp;   // C, N, O, Ne, Fe, residual
  // Background and normalization on the SAME fixed GS98 C/N pattern as the base EOS and the solid-liquid difference
  // D (metal_species_fraction): C and N at their pattern masses, inert = Z*rest. Using the evolved CN ledger here
  // while D uses the pattern left a non-cancelling liquid residual in crystals (2.8% of the correction in a CN-processed core).
  // The evolved C/N composition remains a documented base-EOS approximation, applied consistently.
  const double Z=c.Z(),pattern_inert=Z*rest;
  Za[0]=Z*gs98_metals[0].fraction;Za[1]=Z*gs98_metals[1].fraction;Zp=Za;
  for(std::size_t k=0;k<4;++k){Za[2+k]=pattern_inert*f[k];Zp[2+k]=pattern_inert*p[k];}
  // The GS98-pattern reference of metal_group_free_energy_correction is identical for A and B (same T, rho, X, Y3
  // and total Z) and cancels exactly in A-B; only the two group sides are evaluated.
  const auto A=group_side_potential(T,rho,{c.X[0],c.X[1],Za},def,o);
  const auto B=group_side_potential(T,rho,{c.X[0],c.X[1],Zp},def,o);
  for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)out[0][i][j]=A.value[i][j]-B.value[i][j];
  if(channels==1)return out;
  // composition variable index in the correction: 0 X, 1 Y3, 2+g groups (C=2, N=3, O=4, Ne=5, Fe=6, R=7)
  // Z channel at fixed shares on the pattern C/N background: every group scales with Z,
  // dZ_C/dZ = f_C, dZ_N/dZ = f_N, dZ_g/dZ = rest*share_g (variables 2..7 = C, N, O, Ne, Fe, R).
  auto zweights=[&](const std::array<double,4>& sh){return std::array<double,6>{gs98_metals[0].fraction,gs98_metals[1].fraction,
      rest*sh[0],rest*sh[1],rest*sh[2],rest*sh[3]};};
  auto grad=[&](const MetalGroupCorrection& d,const std::array<double,4>& sh,std::size_t ch,unsigned i,unsigned j){
    if(ch<2)return d.defined[ch]?d.gradient[ch][i][j]:0.;
    const auto w=zweights(sh);double s=0;for(std::size_t k=0;k<6;++k)s+=w[k]*d.gradient[2+k][i][j];return s;};
  for(std::size_t ch=0;ch<3;++ch)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j)
    out[1+ch][i][j]=grad(A,f,ch,i,j)-grad(B,p,ch,i,j);
  if(channels==4)return out;
  auto hess=[&](const MetalGroupCorrection& d,const std::array<double,4>& sh,std::size_t a,std::size_t b,unsigned i,unsigned j){
    auto entry=[&](std::size_t u,std::size_t v){return d.defined[u]&&d.defined[v]?d.hessian[u][v][i][j]:0.;};
    const auto w=zweights(sh);
    if(a<2&&b<2)return entry(a,b);
    if(a<2){double s=0;for(std::size_t k=0;k<6;++k)s+=w[k]*entry(a,2+k);return s;}
    if(b<2){double s=0;for(std::size_t k=0;k<6;++k)s+=w[k]*entry(2+k,b);return s;}
    double s=0;for(std::size_t k=0;k<6;++k)for(std::size_t l=0;l<6;++l)s+=w[k]*w[l]*entry(2+k,2+l);return s;};
  const std::array<std::array<std::size_t,2>,6> pairs{{{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}}};
  for(std::size_t n=0;n<6;++n)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j)
    out[4+n][i][j]=hess(A,f,pairs[n][0],pairs[n][1],i,j)-hess(B,p,pairs[n][0],pairs[n][1],i,j);
  return out;
}
namespace {
std::atomic<double> reuse_h{0};std::atomic<bool> reuse_verify{false};
std::atomic<std::size_t> reuse_hits{0},reuse_exact{0};std::mutex reuse_worst_mutex;double reuse_worst_value=0,reuse_worst_p=0;
std::uint64_t ubits(double x){return std::bit_cast<std::uint64_t>(x);}
// Taylor polynomial of an order-<=k jet entry set: entry [i][j] at offset (dt, dr) from the anchor.
HelmholtzJet shift(const HelmholtzJet& a,double dt,double dr,unsigned order){
  static constexpr double fact[4]={1,1,2,6};HelmholtzJet o{};
  for(unsigned i=0;i<=order;++i)for(unsigned j=0;i+j<=order;++j){double s=0;
    for(unsigned u=0;i+u<=order;++u)for(unsigned v=0;i+u+j+v<=order;++v)s+=a[i+u][j+v]*std::pow(dt,u)*std::pow(dr,v)/(fact[u]*fact[v]);
    o[i][j]=s;}
  return o;}
}
void set_group_correction_reuse(double h,bool verify){
  if(!std::isfinite(h)||h<0||h>.05)throw std::invalid_argument("group correction reuse spacing must lie in [0,0.05]");
  reuse_h=h;reuse_verify=verify;reuse_hits=0;reuse_exact=0;std::lock_guard l(reuse_worst_mutex);reuse_worst_value=0;reuse_worst_p=0;}
GroupCorrectionReuse group_correction_reuse_statistics(){std::lock_guard l(reuse_worst_mutex);return {reuse_hits.load(),reuse_exact.load(),reuse_worst_value,reuse_worst_p};}
std::array<HelmholtzJet,10> inert_group_eos_correction(double T,double rho,const Composition& c,std::size_t channels,
    const MetalGroupPotentialOptions& o,double minimum_inert) {

  const double h=reuse_h.load(std::memory_order_relaxed);
  if(!(h>0)||!c.inert_group_shares)return exact_inert_group_eos_correction(T,rho,c,channels,o,minimum_inert);
  const double lt=std::log(T),lr=std::log(rho);
  const auto iT=static_cast<std::int64_t>(std::llround(lt/h)),iR=static_cast<std::int64_t>(std::llround(lr/h));
  struct Entry{bool valid{};std::array<std::uint64_t,24> key{};std::array<HelmholtzJet,10> jets{};};
  static constexpr std::size_t slots=8192;thread_local std::vector<Entry> cache(slots);
  std::array<std::uint64_t,24> key{};std::size_t n=0;
  for(double x:c.X)key[n++]=ubits(x);
  for(double x:*c.inert_group_shares)key[n++]=ubits(x);
  if(c.cn_molality)for(double x:*c.cn_molality)key[n++]=ubits(x);
  key[n++]=static_cast<std::uint64_t>(iT);key[n++]=static_cast<std::uint64_t>(iR);
  // Anchors always hold all 10 channels, so 1-, 4- and 10-channel requests at the same state share one entry.
  key[n++]=static_cast<std::uint64_t>(c.basis)<<8|static_cast<std::uint64_t>(c.metal_inventory)<<16|static_cast<std::uint64_t>(c.cn_mass_convention)<<24;
  key[n++]=ubits(o.liquid_continuation_gamma);key[n++]=ubits(minimum_inert);key[n++]=ubits(h);
  std::uint64_t hash=1469598103934665603ull;for(auto b:key)hash=(hash^b)*1099511628211ull;
  auto& e=cache[hash&(slots-1)];
  if(!(e.valid&&e.key==key)){
    e.jets=exact_inert_group_eos_correction(std::exp(double(iT)*h),std::exp(double(iR)*h),c,10,o,minimum_inert);
    e.key=key;e.valid=true;reuse_exact.fetch_add(1,std::memory_order_relaxed);
  } else reuse_hits.fetch_add(1,std::memory_order_relaxed);
  const double dt=lt-double(iT)*h,dr=lr-double(iR)*h;
  std::array<HelmholtzJet,10> out{};
  out[0]=shift(e.jets[0],dt,dr,3);
  for(std::size_t k=1;k<channels&&k<4;++k)out[k]=shift(e.jets[k],dt,dr,2);
  for(std::size_t k=4;k<channels;++k)out[k]=shift(e.jets[k],dt,dr,1);
  if(reuse_verify.load(std::memory_order_relaxed)){
    const auto x=exact_inert_group_eos_correction(T,rho,c,channels,o,minimum_inert);
    double wv=0,wp=0;for(std::size_t k=0;k<channels;++k)wv=std::max(wv,std::abs(out[k][0][0]-x[k][0][0]));
    wp=std::abs(out[0][0][1]-x[0][0][1]);
    std::lock_guard l(reuse_worst_mutex);reuse_worst_value=std::max(reuse_worst_value,wv);reuse_worst_p=std::max(reuse_worst_p,wp);
  }
  return out;
}
} // namespace ember

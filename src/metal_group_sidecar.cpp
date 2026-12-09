#include "ember/metal_group_sidecar.hpp"
#include "ember/gs98_mixture.hpp"
#include "parallel_evaluate.hpp"
#include "bernoulli.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace ember {
namespace {
[[noreturn]] void fail(const std::string& s){throw std::runtime_error("metal group sidecar: "+s);}
constexpr std::size_t O_INDEX=2,NE_INDEX=3,FE_INDEX=17;   // gs98_metals
double inert_mass(const Composition& c){
  const auto f=sidecar_pattern_fractions();const auto v=group_state(c,f);
  double s=0;for(std::size_t k=0;k<SIDECAR_GROUPS;++k)s+=v[GROUP_INERT+k];return s;}
}
std::vector<std::vector<MetalGroupSpecies>> sidecar_inert_groups(){
  if(gs98_metals.size()<=FE_INDEX||gs98_metals[O_INDEX].charge!=8||gs98_metals[NE_INDEX].charge!=10||gs98_metals[FE_INDEX].charge!=26)
    fail("unexpected GS98 metal ordering");
  std::vector<std::vector<MetalGroupSpecies>> g{{{gs98_metals[O_INDEX].mass_number,8,1}},{{gs98_metals[NE_INDEX].mass_number,10,1}},
      {{gs98_metals[FE_INDEX].mass_number,26,1}},{}};
  double r=0;for(std::size_t k=4;k<gs98_metals.size();++k)if(k!=FE_INDEX)r+=gs98_metals[k].fraction;
  for(std::size_t k=4;k<gs98_metals.size();++k)if(k!=FE_INDEX)
    g[3].push_back({gs98_metals[k].mass_number,gs98_metals[k].charge,gs98_metals[k].fraction/r});
  return g;
}
std::array<double,SIDECAR_GROUPS> sidecar_pattern_fractions(){
  double rest=0;for(std::size_t k=2;k<gs98_metals.size();++k)rest+=gs98_metals[k].fraction;   // inert = all but C, N
  const double o=gs98_metals[O_INDEX].fraction/rest,ne=gs98_metals[NE_INDEX].fraction/rest,fe=gs98_metals[FE_INDEX].fraction/rest;
  return {o,ne,fe,1-o-ne-fe};
}
MetalGroupSidecar pattern_sidecar(const Model& m){
  MetalGroupSidecar s;s.age=m.age;s.fraction.assign(m.size(),sidecar_pattern_fractions());return s;}

MetalGroupSidecarStep advance_metal_group_sidecar(MetalGroupSidecar& s,const Model& before,const Model& after,
    const MetalGroupFaces& faces,const MixingRegions& regions,const std::function<double(double,double,const Composition&)>& solid,
    const MetalGroupSidecarOptions& o){
  const std::size_t N=after.size();
  if(before.size()!=N||s.fraction.size()!=N)fail("cell count changed; a remap needs its own audit");
  for(std::size_t i=0;i<N;++i)if(before.m[i]!=after.m[i])fail("mass nodes changed; a remap needs its own audit");
  if(s.age!=before.age)fail("sidecar age does not match the model before the step");
  const double dt=after.age-before.age;if(!(dt>0))fail("non-positive step");
  if(!(o.substeps>=1))fail("substeps must be positive");
  const auto w=nodal_mass_weights(after);
  std::vector<double> I0(N),I1(N);for(std::size_t i=0;i<N;++i){I0[i]=inert_mass(before.comp[i]);I1[i]=inert_mass(after.comp[i]);}
  // Bulk inert face rate (g/s, outward positive) from the main solve's change, closed centre.
  // Both ends are closed. Accumulating only from the centre leaves the outer faces with roundoff of the large inner
  // sums, which a drained outer cell (inert ~1e-15) cannot absorb. Each face takes the side (centre or surface) whose
  // summed term magnitude is smaller, with compensated summation.
  std::vector<double> term(N),Jb(N-1);double total=0;
  for(std::size_t i=0;i<N;++i){term[i]=w[i]*(I1[i]-I0[i])/dt;total+=w[i]*I1[i];}
  auto kahan=[](double& s,double& c,double x){const double y=x-c,t=s+y;c=(t-s)-y;s=t;};
  std::vector<double> fromc(N-1),errc(N-1);{double sm=0,c=0,e=0;for(std::size_t i=0;i+1<N;++i){kahan(sm,c,-term[i]);e+=std::abs(term[i]);fromc[i]=sm;errc[i]=e;}}
  double acc;{double sm=0,c=0;for(std::size_t i=0;i<N;++i)kahan(sm,c,-term[i]);acc=sm;}
  {double sm=0,c=0,e=0;for(std::size_t i=N-1;i-->0;){kahan(sm,c,term[i+1]);e+=std::abs(term[i+1]);Jb[i]=e<errc[i]?sm:fromc[i];}}
  MetalGroupSidecarStep r;r.bulk_closure=std::abs(acc)*dt/total;
  std::array<double,SIDECAR_GROUPS> inv0{};
  for(std::size_t k=0;k<SIDECAR_GROUPS;++k)for(std::size_t i=0;i<N;++i)inv0[k]+=w[i]*s.fraction[i][k]*I0[i];
  std::vector<bool> mixed(N-1,false);for(const auto& [a,b]:regions)for(std::size_t i=a;i+1<b;++i)mixed[i]=true;
  // Group masses (g/g); the storage reference moves from before to after linearly across substeps.
  std::vector<std::array<double,SIDECAR_GROUPS>> g(N);
  for(std::size_t i=0;i<N;++i)for(std::size_t k=0;k<SIDECAR_GROUPS;++k)g[i][k]=s.fraction[i][k]*I0[i];
  std::vector<double> G(N-1,0.);
  if(o.mixing_conductance)for(std::size_t i=0;i+1<N;++i)if(!mixed[i]){G[i]=o.mixing_conductance(i);
    if(!(std::isfinite(G[i])&&G[i]>=0))fail("invalid turbulent mixing conductance");
    if(std::min(I1[i],I1[i+1])<o.minimum_inert)G[i]=0;if(G[i]>0)++r.mixing_faces;}
  const double h=dt/o.substeps;double heat=0;
  for(int sub=0;sub<o.substeps;++sub){
    const double t1=double(sub+1)/o.substeps;std::vector<double> It(N);for(std::size_t i=0;i<N;++i)It[i]=I0[i]+t1*(I1[i]-I0[i]);
    // Lagged face responses at the accepted structure and the current group shares.
    std::vector<GroupFaceResponse> fr(N-1);std::vector<GroupVector> force(N-1);std::vector<char> on(N-1,0);std::vector<double> solid_scale(N-1,1.);
    auto state=[&](std::size_t i){std::array<double,SIDECAR_GROUPS> f;double t=0;for(double x:g[i])t+=x;
      for(std::size_t k=0;k<SIDECAR_GROUPS;++k)f[k]=g[i][k]/t;return group_state(after.comp[i],f);};
    std::vector<GroupVector> st(N);for(std::size_t i=0;i<N;++i)st[i]=state(i);
    double qsub=0;
    // Faces are independent here (const state, per-face outputs); evaluate them on the selected threads and count
    // the face classes serially afterwards. Approximate EOS caches may retain different anchors on each thread.
    std::vector<char> status(N-1,0);   // 0 skip, 1 drained, 2 cold, 3 solid, 4 active, 5 failed, 6 solid failed, 7 solid active
    detail::independent_evaluations(N-1,std::max<std::size_t>(1,o.threads),[&](std::size_t i){
      if(mixed[i])return;
      // Relative group transport only where both cells hold metal (as the trace replay domain): in drained layers the
      // separately linearized zero-sum fluxes are larger than the cell content. Bulk transport still applies there.
      if(std::min(I1[i],I1[i+1])<o.minimum_inert){status[i]=1;return;}
      const double T=std::exp(.5*(after.y[i].lnT+after.y[i+1].lnT));
      if(std::exp(std::min(after.y[i].lnT,after.y[i+1].lnT))<o.minimum_temperature){status[i]=2;return;}
      const double rho=.5*(std::exp(after.y[i].lnrho)+std::exp(after.y[i+1].lnrho));
      if(solid){const double ws=solid(T,rho,mean_composition(after.comp[i],after.comp[i+1]));
        if(ws>o.liquid_solid_fraction){
          if(!(o.solid_mobility>0)){status[i]=3;return;}   // baseline: frozen groups in crystallized material
          status[i]=3;solid_scale[i]=1-(1-o.solid_mobility)*ws;}}
      try{fr[i]=faces.eval(after.m[i],after.m[i+1],after.y[i],after.comp[i],st[i],after.y[i+1],after.comp[i+1],st[i+1],true);
        faces.rates(after.m[i],after.m[i+1],after.y[i],after.comp[i],st[i],after.y[i+1],after.comp[i+1],st[i+1],nullptr,nullptr,&force[i]);
        bool finite=true;for(std::size_t k=0;k<SIDECAR_GROUPS;++k){const std::size_t c=GROUP_INERT+k;
          finite=finite&&std::isfinite(fr[i].rate[c])&&std::isfinite(fr[i].dleft[c][c])&&std::isfinite(fr[i].dright[c][c])&&std::isfinite(force[i][c]);}
        if(!finite)throw std::runtime_error("non-finite face response");
        on[i]=1;}
      catch(const std::exception&){on[i]=0;status[i]=status[i]==3?6:5;return;}
      if(status[i]!=3)status[i]=4;else status[i]=7;
    });
    if(sub==0)for(char c:status) {
      if(c==1)++r.drained_faces;else if(c==2)++r.cold_faces;
      else if(c==3)++r.solid_faces;else if(c==4)++r.active_faces;else if(c==5)++r.failed_faces;
      else if(c==6){++r.solid_faces;++r.failed_faces;}else if(c==7){++r.solid_faces;++r.active_faces;}
    }
    // Relative rates and their dissipation.
    std::vector<std::array<double,SIDECAR_GROUPS>> Jrel(N-1);
    for(std::size_t i=0;i+1<N;++i){if(!on[i])continue;double Jt=0,gt=0;std::array<double,SIDECAR_GROUPS> fm;
      for(std::size_t k=0;k<SIDECAR_GROUPS;++k){Jt+=fr[i].rate[GROUP_INERT+k];fm[k]=.5*(st[i][GROUP_INERT+k]+st[i+1][GROUP_INERT+k]);gt+=fm[k];}
      const double T=std::exp(.5*(after.y[i].lnT+after.y[i+1].lnT));
      for(std::size_t k=0;k<SIDECAR_GROUPS;++k){Jrel[i][k]=o.mobility*solid_scale[i]*(fr[i].rate[GROUP_INERT+k]-fm[k]/gt*Jt);
        qsub-=T*Jrel[i][k]*force[i][GROUP_INERT+k];}}
    heat+=qsub*h;r.heat_rate+=qsub/o.substeps;
    // Turbulent share mixing (not dissipation of the microscopic kernel; excluded from heat). The relative flux
    // G*(g_k,L - g_k,R) - fbar_k*G*(I_L - I_R) with fbar_k the face-mean share equals G*Ibar*(f_k,L - f_k,R). It is
    // written at the NEW substep inert totals It, the storage reference of the implicit update: cl = G*Ibar/It_L,
    // cr = -G*Ibar/It_R, Ibar = (It_L + It_R)/2. Summed over groups it vanishes exactly at sum_k g = It, the bulk
    // solution, so cell totals and group inventories are kept also while the bulk inert changes. Added after the
    // microscopic flux matching, unscaled.
    std::vector<double> cl(N-1,0.),cr(N-1,0.);
    for(std::size_t i=0;i+1<N;++i){if(!(G[i]>0))continue;
      const double Ibar=.5*(It[i]+It[i+1]);cl[i]=G[i]*Ibar/It[i];cr[i]=-G[i]*Ibar/It[i+1];}
    // Implicit update for O, Ne, Fe; residual is the remainder.
    std::vector<std::array<double,SIDECAR_GROUPS>> next(N);
    for(std::size_t k=0;k<SIDECAR_GROUPS;++k){const std::size_t c=GROUP_INERT+k;
      std::vector<double> rhs(N),out(N-1,0.),in(N-1,0.);
      for(std::size_t i=0;i<N;++i)rhs[i]=w[i]/h*g[i][k];
      // the storage reference: g is advanced at the interpolated cell inert mass (bulk part moves It)
      for(std::size_t i=0;i+1<N;++i){
        // bulk: donor-cell share at the new state, F = (g_donor / I_donor) Jb
        double a=0,b=0;
        if(Jb[i]>0)a=Jb[i]/It[i];else b=Jb[i]/It[i+1];
        if(on[i]){double al=o.mobility*solid_scale[i]*fr[i].dleft[c][c],ar=o.mobility*solid_scale[i]*fr[i].dright[c][c];
          if(!(al>=0&&ar<=0)){++r.sg_faces;const double D=.5*(al-ar),v=al+ar;
            if(D>0&&std::isfinite(D)){al=D*detail::bernoulli(-v/D).value;ar=-D*detail::bernoulli(v/D).value;}else{al=std::max(v,0.);ar=std::min(v,0.);}}
          // Flux-matched to the actual relative rate when the linear form agrees within a factor 100. Otherwise (sign
          // disagreement, or a group drained on one side) use donor-cell advection with velocity J_rel / face-mean
          // content: positivity-preserving and proportional to the donor content. Dividing by the donor content
          // alone would turn a neighbour-set rate into a runaway drain of an already depleted cell.
          const double lin=al*g[i][k]+ar*g[i+1][k],ratio=lin!=0?Jrel[i][k]/lin:0.;
          r.relative_flux+=std::abs(Jrel[i][k])*h;
          if(ratio>1/o.matching_bound&&ratio<o.matching_bound&&std::isfinite(ratio)){al*=ratio;ar*=ratio;}
          else{++r.donor_faces;r.donor_flux+=std::abs(Jrel[i][k])*h;r.donor_max_q=std::max(r.donor_max_q,std::abs(Jrel[i][k])*h);
            if(o.fallback==0){const double u=Jrel[i][k]/(.5*(g[i][k]+g[i+1][k]));
              al=std::max(u,0.);ar=std::min(u,0.);if(!std::isfinite(u))al=ar=0;}}
          a+=al;b+=ar;}
        a+=cl[i];b+=cr[i];
        if(!(a>=0 && b<=0 && std::isfinite(a+b)))fail("group sidecar: face coefficients are not an M-matrix");
        out[i]=a;in[i]=-b;}
      // Conservative M-matrix (column sums = storage w/h). Thomas elimination written without cancellation: with the
      // excess e_i = d'_i - out_i, e_i = w_i/h + in_(i-1) e_(i-1)/(e_(i-1) + out_(i-1)). Plain d - l*u/d' loses the
      // storage term when face couplings exceed it by more than 1/epsilon (tiny central cells, Gyr steps).
      std::vector<double> e(N),dp(N);
      for(std::size_t i=0;i<N;++i) {
        e[i]=w[i]/h;
        if(i>0){const double f=e[i-1]/dp[i-1];e[i]+=in[i-1]*f;rhs[i]+=out[i-1]*rhs[i-1]/dp[i-1];}
        dp[i]=e[i]+(i+1<N?out[i]:0.);
      }
      next[N-1][k]=rhs[N-1]/dp[N-1];for(std::size_t i=N-1;i-->0;)next[i][k]=(rhs[i]+in[i]*next[i+1][k])/dp[i];}
    // All four groups are solved; the separately linearized relative fluxes sum to zero only at the lagged state, so a
    // small per-cell mismatch sum(g) - I_t remains. It is removed by a proportional (conservative per cell) scaling
    // whose size is recorded; a non-positive group is an error, never clipped.
    for(std::size_t i=0;i<N;++i){double t=0;for(std::size_t k=0;k<SIDECAR_GROUPS;++k){
        if(!(next[i][k]>0)||!std::isfinite(next[i][k])){
          if(std::getenv("SIDECAR_DEBUG")){std::fprintf(stderr,"FAIL cell %zu group %zu q %.6f X %.3e It %.3e I0 %.3e I1 %.3e\n",i,k,after.m[i]/after.m.back(),after.comp[i].X[0],It[i],I0[i],I1[i]);
            for(std::size_t j=(i>2?i-2:0);j<std::min(N,i+3);++j){std::fprintf(stderr,"  cell %zu It %.3e g",j,It[j]);for(std::size_t kk=0;kk<SIDECAR_GROUPS;++kk)std::fprintf(stderr," %.3e",g[j][kk]);
              std::fprintf(stderr," next");for(std::size_t kk=0;kk<SIDECAR_GROUPS;++kk)std::fprintf(stderr," %.3e",next[j][kk]);
              if(j+1<N)std::fprintf(stderr," | face Jb %.3e on %d Jrel %.3e %.3e %.3e %.3e",Jb[j],int(on[j]),Jrel[j][0],Jrel[j][1],Jrel[j][2],Jrel[j][3]);std::fprintf(stderr,"\n");}}
          fail("non-positive group mass at cell "+std::to_string(i)+" (not clipped)");}
        t+=next[i][k];}
      const double scale=It[i]/t;r.max_normalization=std::max(r.max_normalization,std::abs(scale-1));
      if(std::getenv("SIDECAR_DEBUG")&&std::abs(scale-1)>1e-2){std::fprintf(stderr,"cell %zu q %.5f X %.3e I0 %.3e It %.3e scale %.4g g_old",i,after.m[i]/after.m.back(),after.comp[i].X[0],I0[i],It[i],scale);
        for(std::size_t k=0;k<SIDECAR_GROUPS;++k)std::fprintf(stderr," %.3e",g[i][k]);std::fprintf(stderr," next");for(std::size_t k=0;k<SIDECAR_GROUPS;++k)std::fprintf(stderr," %.3e",next[i][k]);
        std::fprintf(stderr," Jb %.3e %.3e on %d %d\n",i?Jb[i-1]:0.,i+1<N?Jb[i]:0.,i?int(on[i-1]):-1,i+1<N?int(on[i]):-1);}
      for(std::size_t k=0;k<SIDECAR_GROUPS;++k)next[i][k]*=scale;}
    g=std::move(next);
  }
  // Instantaneous mixing regions: homogeneous shares (conservative).
  for(const auto& [a,b]:regions){if(b-a<2)continue;std::array<double,SIDECAR_GROUPS> m{};double W=0;
    for(std::size_t i=a;i<b;++i){W+=w[i]*I1[i];for(std::size_t k=0;k<SIDECAR_GROUPS;++k)m[k]+=w[i]*g[i][k];}
    for(std::size_t i=a;i<b;++i)for(std::size_t k=0;k<SIDECAR_GROUPS;++k)g[i][k]=m[k]/W*I1[i];}
  for(std::size_t i=0;i<N;++i)for(std::size_t k=0;k<SIDECAR_GROUPS;++k)s.fraction[i][k]=g[i][k]/I1[i];
  for(std::size_t k=0;k<SIDECAR_GROUPS;++k){double v=0;for(std::size_t i=0;i<N;++i)v+=w[i]*g[i][k];r.inventory_change[k]=v/inv0[k]-1;}
  s.age=after.age;s.heat+=heat;s.steps+=1;
  r.centre_O=s.fraction[0][0];r.centre_Ne=s.fraction[0][1];r.centre_Fe=s.fraction[0][2];
  return r;
}
void write_metal_group_sidecar(const std::string& checkpoint,const MetalGroupSidecar& s){
  const std::string path=checkpoint+".groups",tmp=path+".tmp";
  {std::ofstream out(tmp);out<<std::setprecision(17)<<"EMBER_METAL_GROUP_SIDECAR 2 O Ne Fe residual\n"<<s.age<<' '<<s.fraction.size()<<' '<<s.heat<<' '<<s.steps<<' '<<s.share_energy<<' '<<s.radiated<<'\n';
    for(const auto& f:s.fraction){for(double x:f)out<<x<<' ';out<<'\n';}
    if(!out)fail("cannot write "+tmp);}
  std::filesystem::rename(tmp,path);
}
bool read_metal_group_sidecar(const std::string& checkpoint,double age,std::size_t cells,MetalGroupSidecar& s){
  std::ifstream in(checkpoint+".groups");if(!in)return false;std::string magic;int version;
  std::getline(in,magic);const bool v2=magic.rfind("EMBER_METAL_GROUP_SIDECAR 2",0)==0;
  if(!v2&&magic.rfind("EMBER_METAL_GROUP_SIDECAR 1",0)!=0)fail("unknown sidecar format");
  std::size_t n;in>>s.age>>n>>s.heat>>s.steps;s.share_energy=0;s.radiated=0;if(v2)in>>s.share_energy>>s.radiated;if(s.age!=age)fail("sidecar age differs from the checkpoint");
  if(n!=cells)fail("sidecar cell count differs from the checkpoint");(void)version;
  s.fraction.assign(n,{});for(auto& f:s.fraction)for(double& x:f)in>>x;if(!in)fail("truncated sidecar");
  return true;
}
} // namespace ember

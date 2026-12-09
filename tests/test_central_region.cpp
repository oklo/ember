// Optional central homogeneous region: the hard mass bound, respect for existing instantaneous regions, and a
// conservative one-time homogenization (including a region without inert metal).
#include "ember/evolution.hpp"
#include "ember/metal_cn_transport.hpp"
#include "ember/constants.hpp"
#include <cmath>
#include <cstdio>
using namespace ember;
static int failures=0;
static void check(bool ok,const char* what){std::printf("%s %s\n",ok?"PASS":"FAIL",what);if(!ok)++failures;}
static Composition material(double X,double Z){
  auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[1]=2e-4;c.X[2]-=2e-4;c.cn_molality=initial_gs98_cn(c);return explicit_cn_material(c);
}
int main(){
  // Almost isothermal radiative model: lnT falls by 1e-9 per cell, so the temperature test admits every cell and
  // only the mass bound limits the region. A composition gradient runs through all cells.
  Model m;m.M=.1*constants::Msun;m.luminosity_grid=LuminosityGrid::volume_faces;const std::size_t N=40;
  for(std::size_t i=0;i<N;++i){const double q=std::pow(10.,-10+.25*double(i));
    m.m.push_back(m.M*(i+1==N?1.:std::min(q,1.)));m.y.push_back({std::log(1e8*double(i+1)),std::log(300.),std::log(8.6e6)-1e-9*double(i),1e30});
    m.comp.push_back(material(.16+1e-6*double(i),.0204-1e-7*double(i)));}
  MixingRegions single;for(std::size_t i=0;i<N;++i)single.emplace_back(i,i+1);
  const double bound=1e-6;
  const auto merged=merge_central_region(single,m,1e-5,bound);
  const auto end=merged.front().second;
  double mass=0;{const auto w=nodal_mass_weights(m);for(std::size_t i=0;i<end;++i)mass+=w[i];
   check(end>1 && mass<=bound*m.M && mass+w[end]>bound*m.M,"mass bound limits an isothermal central region's actual mass");}
  bool kept=merged.size()==1+(N-end);for(std::size_t k=1;k<merged.size();++k)kept&=merged[k].second-merged[k].first==1;
  check(kept,"cells outside the bound keep their own regions (gradients not erased)");
  std::printf("  merged cells [0,%zu), region mass fraction %.3e\n",end,mass/m.M);
  check(merge_central_region(single,m,0,bound)==single,"no drop: partition unchanged");
  // An existing physical instantaneous region covering the centre is left alone.
  MixingRegions convective{{0,30}};for(std::size_t i=30;i<N;++i)convective.emplace_back(i,i+1);
  check(merge_central_region(convective,m,1e-5,bound)==convective,"existing central convective region unchanged");
  // A region straddling the bound is never split: only whole leading regions merge.
  MixingRegions straddle;for(std::size_t i=0;i<5;++i)straddle.emplace_back(i,i+1);straddle.emplace_back(5,30);
  for(std::size_t i=30;i<N;++i)straddle.emplace_back(i,i+1);
  const auto s=merge_central_region(straddle,m,1e-5,bound);
  check(s.front()==std::pair<std::size_t,std::size_t>{0,5} && s[1]==std::pair<std::size_t,std::size_t>{5,30},"straddling region not split");
  // Conservative homogenization: species and group inventories, one common composition, energy estimate.
  auto conserve=[&](double Z0,const char* label){
    Model h=m;for(std::size_t i=0;i<N;++i)h.comp[i]=material(.16+1e-5*double(i),Z0>0?Z0-1e-6*double(i):0.);
    std::vector<std::array<double,4>> f(N);for(std::size_t i=0;i<N;++i)f[i]={.5-.01*double(i%7),.2,.2,.1+.01*double(i%7)};
    for(std::size_t i=0;i<N;++i)h.comp[i].inert_group_shares=f[i];
    const auto w=nodal_mass_weights(h);
    auto inventory=[&](const Model& x,const std::vector<std::array<double,4>>& g){std::array<long double,11> t{};
      for(std::size_t i=0;i<N;++i){const auto v=metal_cn_abundances(x.comp[i]);for(std::size_t k=0;k<7;++k)t[k]+=w[i]*v[k];
        for(std::size_t k=0;k<4;++k)t[7+k]+=w[i]*v[5]*g[i][k];}return t;};
    const auto before=inventory(h,f);
    const auto r=homogenize_region(h,0,end,&f,true,[](double,double,const Composition& c){return 1e12*c.X[0];});
    const auto after=inventory(h,f);double worst=0;
    for(std::size_t k=0;k<11;++k)worst=std::max(worst,double(std::abs(after[k]-before[k])/std::max(std::abs(before[k]),1e-300L)));
    bool same=true;for(std::size_t i=1;i<end;++i)same&=h.comp[i]==h.comp[0]&&f[i]==f[0];
    bool untouched=true;for(std::size_t i=end;i<N;++i)untouched&=f[i]==std::array<double,4>{.5-.01*double(i%7),.2,.2,.1+.01*double(i%7)};
    std::printf("  %s: mass fraction %.3e, max change %.3e, energy change %.3e erg, worst relative inventory %.2e%s\n",label,
      r.mass_fraction,r.maximum_abundance_change,r.energy_change_erg,worst,r.zero_inert?" (no inert)":"");
    char what[160];std::snprintf(what,sizeof what,"%s: inventories kept, one composition, outside cells untouched",label);
    check(worst<1e-12&&same&&untouched&&std::isfinite(r.energy_change_erg)&&r.mass_fraction<=bound,what);
    return r;};
  conserve(.0204,"ordinary region");
  const auto z=conserve(0,"region without metals");
  check(z.zero_inert,"zero-inert case detected and handled without division");
  {
    // Post-update edge: a stratified pair [24,26) becomes one instantaneous region after a group-share update.
    Model h=m;std::vector<std::array<double,4>> f(N,{.4,.1,.3,.2});
    for(std::size_t i=0;i<N;++i){h.comp[i]=material(.16+1e-6*double(i/2*2),.0204);h.comp[i].inert_group_shares=f[i];}
    h.comp[25]=material(.16+3e-6,.0203);f[25]={.41,.1,.29,.2};h.comp[25].inert_group_shares=f[25];
    MixingRegions part;for(std::size_t i=0;i<N;){const std::size_t e=std::min(N,i+2);part.emplace_back(i,e);i=e;}
    const auto fixed=[&](const Model&){return part;};
    const auto energy=[](double,double,const Composition& c){return 1e12*c.X[0];};
    const auto w=nodal_mass_weights(h);
    auto inventory=[&](const Model& x,const std::vector<std::array<double,4>>& g){std::array<long double,11> t{};
      for(std::size_t i=0;i<N;++i){const auto v=metal_cn_abundances(x.comp[i]);for(std::size_t k=0;k<7;++k)t[k]+=w[i]*v[k];
        for(std::size_t k=0;k<4;++k)t[7+k]+=w[i]*v[5]*g[i][k];}return t;};
    const auto before=inventory(h,f);const Model untouched=h;
    // Bounds exceeded: explicit refusal and nothing changes.
    {Model t=h;auto g=f;bool refused=false;
     try{homogenize_nonuniform_regions(t,fixed,&g,true,energy,1e-12,1e-2);}catch(const std::domain_error&){refused=true;}
     check(refused && t.comp==h.comp && g==f,"post-update mixing refuses beyond its mass bound and leaves the state unchanged");
     refused=false;try{homogenize_nonuniform_regions(t,fixed,&g,true,energy,1e-2,1e-9);}catch(const std::domain_error&){refused=true;}
     check(refused && t.comp==h.comp && g==f,"post-update mixing refuses beyond its abundance bound");}
    const auto r=homogenize_nonuniform_regions(h,fixed,&f,true,energy,1e-2,1e-2);
    const auto after=inventory(h,f);double worst=0;
    for(std::size_t k=0;k<11;++k)worst=std::max(worst,double(std::abs(after[k]-before[k])/std::max(std::abs(before[k]),1e-300L)));
    bool only=true;for(std::size_t i=0;i<N;++i)if(i!=24&&i!=25)only=only&&h.comp[i]==untouched.comp[i];
    std::printf("  post-update edge: %zu region(s), %zu pass(es), union mass %.3e, max change %.3e, energy %.3e erg, worst inventory %.2e\n",
      r.regions,r.passes,r.mass_fraction,r.maximum_abundance_change,r.energy_change_erg,worst);
    check(r.regions==1 && h.comp[24].same_bulk_composition(h.comp[25]) && only && worst<1e-12 && r.mass_fraction>0,
      "post-update edge: only the nonuniform region mixes, inventories kept");
    // Bulk abundances can already match while the EOS-active group shares do
    // not. A thermal/mixing completion must mix those inventories as well.
    f[24]={.42,.1,.28,.2};h.comp[24].inert_group_shares=f[24];
    const auto group_before=inventory(h,f);
    const auto gr=homogenize_nonuniform_regions(h,fixed,&f,true,energy,1e-2,1e-2,64,true);
    const auto group_after=inventory(h,f);double group_error=0;
    for(std::size_t k=7;k<11;++k)group_error=std::max(group_error,
        double(std::abs(group_after[k]-group_before[k])/std::abs(group_before[k])));
    check(gr.regions==1 && h.comp[24]==h.comp[25] && group_error<1e-12,
        "group-only contrast mixes conservatively when explicitly requested");
    // A partition that keeps exposing new nonuniform regions must fail explicitly.
    Model u=untouched;auto g=std::vector<std::array<double,4>>(N,{.4,.1,.3,.2});
    for(std::size_t i=0;i<N;++i)u.comp[i]=material(.16+1e-6*double(i),.0204);
    std::size_t calls=0;bool failed=false;
    const auto moving=[&](const Model&){MixingRegions q;const std::size_t k=2*(calls++);for(std::size_t i=0;i<N;){
      const std::size_t e=(i==k)?std::min(N,i+2):i+1;q.emplace_back(i,e);i=e;}return q;};
    try{homogenize_nonuniform_regions(u,moving,&g,true,energy,1e-2,1e-2,3);}catch(const std::domain_error&){failed=true;}
    check(failed,"unstable post-update partition fails explicitly after the pass limit");
  }
  {
    // Each averaging changes X by less than 0.013, but their combined effect is 0.015.
    Model h;h.M=3;h.envelope_mass=.5;h.luminosity_grid=LuminosityGrid::volume_faces;
    for(std::size_t i=0;i<3;++i) {
      h.m.push_back(.5+double(i));h.y.push_back(m.y[i]);
      h.comp.push_back(material(std::array<double,3>{.1,.118,.127}[i],.0204));
    }
    const auto original=h.comp;
    const auto growing=[](const Model& x) {
      return x.comp[0].same_bulk_composition(x.comp[1])?MixingRegions{{0,1},{1,3}}:MixingRegions{{0,2},{2,3}};
    };
    bool refused=false;
    try{homogenize_nonuniform_regions(h,growing,nullptr,false,{},1,.013);}
    catch(const std::domain_error&){refused=true;}
    check(refused && h.comp==original,"successive mixing is bounded by total abundance change and refuses transactionally");
    const auto r=homogenize_nonuniform_regions(h,growing,nullptr,false,{},1,.02);
    check(std::abs(r.maximum_abundance_change-.015)<1e-12 && h.comp[0].same_bulk_composition(h.comp[2]),
        "contiguous growth records the net abundance change");
  }
  std::printf("%d failures\n",failures);return failures?1:0;
}

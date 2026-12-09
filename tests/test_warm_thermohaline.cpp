// Optional warm Kippenhahn thermohaline closure (fingering_warm_thermohaline) and its group-share mixing.
// Warm face at the state that stopped the fresh unified track (T 8.64 MK, rho 304, X 0.160, Z 0.0204): refused
// without the closure; with it, a scalar diagonal mixing tensor and no heat flux, linear in the inversion (neutral
// limit), proportional to the efficiency, unchanged by a frozen-structure pressure cancellation, and absent for a
// stabilizing gradient. The group sidecar mixes shares conservatively with the same face conductance.
#include "ember/eos_variable_metal.hpp"
#include "ember/fingering_transport.hpp"
#include "ember/metal_group_sidecar.hpp"
#include "ember/metal_cn_transport.hpp"
#include "ember/convection.hpp"
#include "ember/evolution.hpp"
#include "ember/constants.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>
#include <stdexcept>
using namespace ember;
static int failures=0;
static void check(bool ok,const char* what){std::printf("%s %s\n",ok?"PASS":"FAIL",what);if(!ok)++failures;}
struct ConstantRadiation final:Opacity {
  OpacityState eval(double,double,const Composition&)const override{return {1.,0,0};}
  const char* name()const override{return "constant test opacity";}
};
static Composition material(double X,double Z){
  auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[1]=2.1e-4;c.X[2]-=2.1e-4;c.cn_molality=initial_gs98_cn(c);return explicit_cn_material(c);
}
int main(int argc,char**argv)try{
  const char* family=argc>1?argv[1]:std::getenv("EMBER_COLD_HELIUM_FAMILY");
  const char* collisions=argc>2?argv[2]:std::getenv("EMBER_COLLISION_TABLE");
  if(!family||!collisions){std::printf("requires an EOS family and collision table\n");return 77;}
  ColdHeliumOptions o;o.mixture_phase=true;o.liquid_continuation_gamma=200;o.dense_transition=true;
  VariableMetalHelmholtzEos eos(family,HelmholtzTableEos::Mixture::allow_documented_proxy,
      VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,o,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
  ScreenedCollisionTransport col(collisions);ScreenedMetalMicroscopicTransport base(eos,col,true,5e4);
  ConstantRadiation radiation;set_composition_buoyancy_reuse(0);
  auto transport=[&](double alpha){auto t=std::make_unique<BrownFingeringTransport>(eos,radiation,base,col,OscillatoryMixing::growth_squared);
    if(alpha>0)t->select_warm_thermohaline(alpha);return t;};
  // Central face of the v2 final model (cells 1,2); a radiative gradient 0.2 of the hydrostatic contrast.
  const double ml=2.730411e22,mh=3.736170e22,lnr0=14.836828607507108,lnr1=14.941364728016088;
  const double lnT=15.971561051453325,lnrho=5.7184264531187736,X=.1601,Z=.0204;
  const auto a=material(X,Z);
  const double P=eos.eval(std::exp(lnT),std::exp(lnrho),a).P,rb=.5*(std::exp(lnr0)+std::exp(lnr1));
  const double dp=-constants::G*.5*(ml+mh)*(mh-ml)/(4*std::numbers::pi*std::pow(rb,4)*P);
  const Point lo{lnr0,lnrho,lnT,0},hi{lnr1,lnrho+.6*dp,lnT+.2*dp,0};
  auto face=[&](double alpha,double dZ,const Point& h){return transport(alpha)->face(1,ml,mh,lo,a,h,material(X,Z+dZ));};
  // 1. Warm face: refused without the closure; scalar diagonal tensor, no heat, with it.
  bool refused=false;try{(void)face(0,1e-9,hi);}catch(const std::domain_error&){refused=true;}
  check(refused,"warm metal inversion refused without the closure");
  const auto f=face(2,1e-9,hi);
  bool diagonal=f.mass_conductance>0&&f.diffusivity>0&&f.heat_luminosity==0;
  for(int j=0;j<3;++j)for(int k=0;k<3;++k)diagonal&=f.mixing_conductance[j][k]==(j==k?f.mass_conductance:0.);
  check(diagonal,"warm face: positive scalar diagonal mixing, no heat");
  {
    auto grouped_a=a,grouped_b=material(X,Z+1e-9);
    grouped_a.inert_group_shares=std::array<double,4>{.4,.2,.1,.3};
    grouped_b.inert_group_shares=std::array<double,4>{.3,.1,.2,.4};
    const auto saved_a=grouped_a,saved_b=grouped_b;
    auto selected=transport(2);selected->select_pattern_metal_mixture(true);
    const auto pattern=selected->face(1,ml,mh,lo,grouped_a,hi,grouped_b);
    check(pattern.diffusivity==f.diffusivity && pattern.mass_conductance==f.mass_conductance
          && pattern.mixing_conductance==f.mixing_conductance,
          "optional fixed-pattern coefficients match the reference mixture");
    check(grouped_a==saved_a && grouped_b==saved_b,"coefficient approximation preserves stored metal groups");
  }
  std::printf("  D=%.4e cm2/s at dZ=1e-9 (alpha 2), density ratio %.4g\n",f.diffusivity,f.density_ratio);
  // 2. Neutral limit: D proportional to the inversion; zero for none or a stabilizing gradient.
  const double d10=face(2,1e-10,hi).diffusivity,d11=face(2,1e-11,hi).diffusivity;
  check(std::abs(d10/f.diffusivity*10-1)<1e-3&&std::abs(d11/f.diffusivity*100-1)<1e-2,"neutral limit: D linear in the inversion");
  check(face(2,0,hi).mass_conductance==0,"no composition contrast: no mixing");
  const auto s=face(2,-1e-9,hi);check(s.mass_conductance==0&&s.heat_luminosity==0,"stabilizing gradient: no mixing");
  // 2b. Across R0 = 1 (Ledoux-unstable, Schwarzschild-stable trial): the marginal rate is held, continuously;
  //     without the closure the face remains ordinary convection (no fingering mixing, no refusal).
  {const double z1=f.density_ratio*1e-9;   // dZ at R0 = 1 (B linear in dZ)
   const double below=face(2,.98*z1,hi).diffusivity,above=face(2,1.02*z1,hi).diffusivity,far=face(2,5*z1,hi).diffusivity;
   std::printf("  R0=1 at dZ~%.3e: D %.5e (R0 1.02) %.5e (R0 0.98) %.5e (R0 0.2)\n",z1,below,above,far);
   check(above>0&&std::abs(below/above-.98)<2e-3&&std::abs(far/above-1)<1e-3,"R0 = 1: continuous, capped at the marginal rate");
   bool quiet=true;try{quiet=face(0,5*z1,hi).mass_conductance==0;}catch(const std::exception&){quiet=false;}
   check(quiet,"Ledoux-unstable face without the closure: ordinary convection, no fingering mixing");}
  // 3. Efficiency scaling.
  check(std::abs(face(20,1e-9,hi).diffusivity/f.diffusivity/10-1)<1e-12,"coefficient scales with alpha (20 vs 2)");
  // 4. Frozen-structure pressure cancellation: an outer density making the EOS pressures equal leaves D unchanged.
  {Point h=hi;const auto b=material(X,Z+1e-9);
   for(int it=0;it<40;++it){const double Ph=eos.eval(std::exp(h.lnT),std::exp(h.lnrho),b).P;
     const double dl=std::log(P/Ph);h.lnrho+=dl; /* near-ideal: dlnP/dlnrho ~ 1 */if(std::abs(dl)<1e-16)break;}
   bool ok=true;double d=0;try{d=face(2,1e-9,h).diffusivity;}catch(const std::exception&e){ok=false;std::printf("  %s\n",e.what());}
   std::printf("  cancelled EOS contrast: dlnP_eos=%.2e, D ratio %.8f\n",
     std::log(eos.eval(std::exp(h.lnT),std::exp(h.lnrho),b).P/P),d/f.diffusivity);
   check(ok&&std::abs(d/f.diffusivity-1)<1e-4,"hydrostatic face contrast: D independent of a cancelled EOS pressure step");}
  // 5. Group-share mixing in the sidecar: conservative, monotone toward the common mean, none at G=0.
  {Model m;m.M=.1*constants::Msun;m.luminosity_grid=LuminosityGrid::volume_faces;const std::size_t N=6;
   const std::array<std::array<double,4>,N> shares{{{.6,.1,.1,.2},{.5,.15,.15,.2},{.4,.2,.2,.2},{.3,.2,.3,.2},{.2,.25,.35,.2},{.1,.3,.4,.2}}};
   for(std::size_t i=0;i<N;++i){m.m.push_back(m.M*double(i+1)/double(N));m.y.push_back({std::log(1e9*double(1+i)),lnrho,lnT-1e-3*double(i),1e30});
     auto c=material(X,Z);c.inert_group_shares=shares[i];m.comp.push_back(c);}
   MetalGroupFaceOptions fo;fo.inert=sidecar_inert_groups();fo.potential_correction=false;MetalGroupFaces faces(eos,col,fo);
   MixingRegions regions;for(std::size_t i=0;i<N;++i)regions.emplace_back(i,i+1);
   auto run=[&](double G,MetalGroupSidecarStep& r){MetalGroupSidecar sc;sc.age=0;for(const auto& x:shares)sc.fraction.push_back(x);
     Model before=m,after=m;after.age=1e13;MetalGroupSidecarOptions go;go.mobility=0;go.substeps=4;
     if(G>0)go.mixing_conductance=[G](std::size_t){return G;};
     r=advance_metal_group_sidecar(sc,before,after,faces,regions,{},go);return sc.fraction;};
   MetalGroupSidecarStep r0,r1;const auto f0=run(0,r0);
   bool same=true;for(std::size_t i=0;i<N;++i)same&=f0[i]==shares[i];check(same,"sidecar: no conductance, no share change (mobility 0)");
   const double w=m.M/double(N),G=w/1e13*.5;const auto f1=run(G,r1);
   bool conserved=true;for(double x:r1.inventory_change)conserved&=std::abs(x)<1e-12;
   double spread0=shares[0][0]-shares[N-1][0],spread1=f1[0][0]-f1[N-1][0];bool normal=true;
   for(const auto& x:f1){double t=0;for(double v:x){normal&=v>0;t+=v;}normal&=std::abs(t-1)<1e-12;}
   std::printf("  O-share spread %.4f -> %.4f, mixing faces %zu, inventory change %.2e %.2e %.2e %.2e, max normalization %.2e\n",spread0,spread1,r1.mixing_faces,r1.inventory_change[0],r1.inventory_change[1],r1.inventory_change[2],r1.inventory_change[3],r1.max_normalization);
   check(conserved,"sidecar: group inventories conserved under turbulent share mixing");
   check(normal&&spread1>0&&spread1<spread0,"sidecar: shares positive, normalized, monotone toward the mean");
   check(r1.mixing_faces==N-1,"sidecar: every face reports turbulent mixing");
   // Couplings far beyond the cell storage (G h/w ~ 1e20, tiny central cells over Gyr steps): the elimination must not
   // lose the storage term to cancellation (a zero pivot spread NaN through every inner cell).
   {MetalGroupSidecarStep rs;const auto fs=run(w/1e13*1e20,rs);bool ok=true;
    for(std::size_t k=0;k<4;++k)ok&=std::abs(rs.inventory_change[k])<1e-12;
    for(const auto& x:fs){double t=0;for(double v:x){ok&=v>0&&std::isfinite(v);t+=v;}ok&=std::abs(t-1)<1e-12;}
    ok&=std::abs(fs[0][0]-fs[N-1][0])<1e-9;
    std::printf("  stiff coupling: O-share spread %.2e, inventory change %.2e\n",fs[0][0]-fs[N-1][0],rs.inventory_change[0]);
    check(ok,"sidecar: coupling 1e20 x storage stays finite, conservative and fully mixed");}
   // Spatially varying inert fractions: unchanged, and with a conservative before->after redistribution of the bulk
   // inert (closed ends) carried by the reconstructed bulk flux while the shares also mix.
   const std::array<double,N> Zb{.015,.018,.021,.024,.020,.017};
   Model vb=m;for(std::size_t i=0;i<N;++i){auto c=material(X,Zb[i]);c.inert_group_shares=shares[i];vb.comp[i]=c;}
   const auto wt=nodal_mass_weights(vb);std::array<double,N> Za=Zb;
   {const double e=.002;Za[3]-=e;Za[1]+=.5*e*wt[3]/wt[1];Za[4]+=.5*e*wt[3]/wt[4];}
   for(bool change:{false,true}){
     Model after=vb;after.age=1e13;
     if(change)for(std::size_t i=0;i<N;++i){auto c=material(X,Za[i]);c.inert_group_shares=shares[i];after.comp[i]=c;}
     MetalGroupSidecar sc;sc.age=0;for(const auto& x:shares)sc.fraction.push_back(x);
     MetalGroupSidecarOptions go;go.mobility=0;go.substeps=4;go.mixing_conductance=[G](std::size_t){return G;};
     const auto r=advance_metal_group_sidecar(sc,vb,after,faces,regions,{},go);
     bool ok=r.max_normalization<1e-12;for(double x:r.inventory_change)ok&=std::abs(x)<1e-12;
     for(const auto& x:sc.fraction){double t=0;for(double v:x){ok&=v>0;t+=v;}ok&=std::abs(t-1)<1e-12;}
     std::printf("  varying Z%s: inventory change %.2e %.2e %.2e %.2e, max normalization %.2e, bulk closure %.2e\n",
       change?" + bulk change":"",r.inventory_change[0],r.inventory_change[1],r.inventory_change[2],r.inventory_change[3],r.max_normalization,r.bulk_closure);
     check(ok,change?"sidecar: varying and changing inert fractions, inventories and cell totals kept"
                    :"sidecar: varying inert fractions, inventories and cell totals kept");}}
  {
    Model before;before.M=.1*constants::Msun;before.luminosity_grid=LuminosityGrid::volume_faces;
    constexpr std::size_t N=65;
    MetalGroupSidecar initial;MixingRegions regions;
    for(std::size_t i=0;i<N;++i) {
      before.m.push_back(before.M*double(i+1)/double(N));
      before.y.push_back({std::log(1e9*double(i+1)),lnrho,lnT-1e-3*double(i),1e30});
      auto c=material(X,Z);const double oxygen=.4+1e-3*double(i);
      // The independent velocity kernel needs every requested species present.
      // Transfer carbon mass between isotopes, preserving total C/N and Z.
      const double carbon=(*c.cn_molality)[0];
      (*c.cn_molality)[0]=.99*carbon;(*c.cn_molality)[1]=.01*carbon*12/13;
      std::array<double,4> shares{oxygen,.2,.2,.6-oxygen};c.inert_group_shares=shares;
      before.comp.push_back(c);initial.fraction.push_back(shares);regions.emplace_back(i,i+1);
    }
    Model after=before;after.age=1e8;
    MetalGroupFaceOptions fo;fo.inert=sidecar_inert_groups();fo.potential_correction=false;
    MetalGroupFaces faces(eos,col,fo);
    (void)faces.eval(before.m[32],before.m[33],before.y[32],before.comp[32],group_state(before.comp[32],initial.fraction[32]),
      before.y[33],before.comp[33],group_state(before.comp[33],initial.fraction[33]),true);
    const auto solid=[&](double T,double,const Composition&){return std::log(T)>lnT-.032?.75:0.;};
    for(double solid_mobility:{0.,.1}) {
      auto serial=initial,parallel=initial;
      MetalGroupSidecarOptions options;options.substeps=2;options.solid_mobility=solid_mobility;
      const auto one=advance_metal_group_sidecar(serial,before,after,faces,regions,solid,options);
      options.threads=8;
      const auto many=advance_metal_group_sidecar(parallel,before,after,faces,regions,solid,options);
      std::printf("  parallel group check: active %zu/%zu failed %zu/%zu solid %zu/%zu fractions equal %d heat equal %d\n",
        one.active_faces,many.active_faces,one.failed_faces,many.failed_faces,one.solid_faces,many.solid_faces,
        serial.fraction==parallel.fraction,serial.heat==parallel.heat);
      check(one.active_faces>0 && one.failed_faces==0 && one.solid_faces>0
          && serial.fraction==parallel.fraction && serial.heat==parallel.heat
          && one.active_faces==many.active_faces && one.solid_faces==many.solid_faces && one.failed_faces==many.failed_faces,
          "parallel group faces retain inventories, heat and liquid/solid face counts");
    }
  }
  std::printf("%d failures\n",failures);return failures?1:0;
}catch(const std::exception& e){std::printf("FAIL exception: %s\n",e.what());return 1;}

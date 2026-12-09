// Conservation and transport checks of independent metal groups.
#include "ember/metal_group_transport.hpp"
#include "ember/gs98_mixture.hpp"
#include <cmath>
#include <cstdio>
#include <iostream>
using namespace ember;
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
Composition ledger(double X,double Y3,double Z,double c12,double c13,double n14){
  auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;
  c.cn_molality=CNAbundances{c12,c13,n14};c.cn_mass_convention=CNMassConvention::explicit_metal_mass;return c;}
int main(){
  const auto c=ledger(2e-8,1e-14,.136,3e-6,8.6e-7,2.37e-3);
  const std::vector<double> f{.55,.13,.1,.21,.01};
  // 1. state <-> composition round trip and ledger consistency
  const auto g=group_state(c,f);const auto back=group_composition(c,g);
  double rt=0;for(std::size_t k=0;k<NSPEC;++k)rt=std::max(rt,std::abs(back.X[k]-c.X[k]));
  for(std::size_t k=0;k<3;++k)rt=std::max(rt,std::abs((*back.cn_molality)[k]-(*c.cn_molality)[k])*14);
  check(rt<1e-16,"group state round trip",rt);
  double inert=0;for(std::size_t a=0;a<5;++a)inert+=g[GROUP_INERT+a];
  check(std::abs(inert+g[2]+g[3]+g[4]-c.Z())<1e-15,"groups sum to Z",inert);
  // 2. mismatched ledger refused
  {auto bad=g;bad[2]*=1.01;bool refused=false;try{check_group_state(c,bad,5);}catch(const std::domain_error&){refused=true;}
   check(refused,"ledger mismatch refused",0);
   auto extra=g;extra[GROUP_INERT+5]=1e-9;refused=false;try{check_group_state(c,extra,5);}catch(const std::domain_error&){refused=true;}
   check(refused,"inactive slot with mass refused",0);}
  // 3. common-group flux equals the production common flux (single inert mass) with every inert group donor-cell
  {const auto c2=ledger(3e-8,2e-14,.12,2.5e-6,8e-7,2.1e-3);const auto g2=group_state(c2,f);
   MetalSpeciesFaceResponse s;s.rate={1e-3,2e-9,-150.};
   for(std::size_t i=0;i<3;++i)for(std::size_t j=0;j<3;++j){s.dleft[i][j]=.1*(i+1)+j;s.dright[i][j]=-.2*(i+1)+j;}
   const auto p=common_metal_cn_flux(s,c,c2,true);const auto q=common_group_flux(s,g,g2,true);
   double w=0;for(std::size_t k=0;k<5;++k)w=std::max(w,std::abs(p.rate[k]-q.rate[k])/std::max(1e-300,std::abs(p.rate[k])));
   double inert_rate=0;for(std::size_t a=0;a<5;++a)inert_rate+=q.rate[GROUP_INERT+a];
   w=std::max(w,std::abs(inert_rate-p.rate[5])/std::abs(p.rate[5]));
   // donor-cell: each inert group's rate share equals its upwind share
   for(std::size_t a=0;a<5;++a)w=std::max(w,std::abs(q.rate[GROUP_INERT+a]/inert_rate-g2[GROUP_INERT+a]/(g2[GROUP_INERT]+g2[GROUP_INERT+1]+g2[GROUP_INERT+2]+g2[GROUP_INERT+3]+g2[GROUP_INERT+4])));
   check(w<1e-13,"common-group flux equals production common flux",w);}
  // 4. absent H: correction channel undefined, no floor, no throw
  {MetalGroupDefinition def;def.groups={{{12,6,1}},{{14,7,1}},{{16,8,1}},{{56,26,1}}};
   const auto d=metal_group_free_energy_correction(2e5,5e4,{0.,1e-6,{1e-3,3e-2,6e-2,1e-2}},def);
   check(!d.defined[0]&&d.defined[1]&&std::isnan(d.gradient[0][0][0])&&std::isfinite(d.gradient[2][0][0]),"absent H undefined channel",0);}
  // 5. correction domain: refused outside the dense liquid domain
  {bool refused=false;try{metal_group_correction_domain(3e6,500,c,ColdHeliumOptions{});}catch(const std::domain_error&){refused=true;}
   check(refused,"correction refused outside its domain",0);
   bool ok=true;try{metal_group_correction_domain(1.93e5,5.06e4,c,ColdHeliumOptions{});}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<'\n';}
   check(ok,"correction domain admits the actual centre",0);}
  // 6. P1342 group screening: the GS98 pattern as one group, and the pattern split into two groups, reproduce the
  //    production pattern screening length; Fe-enriched groups change it; analytic partials match finite differences.
  {const double T=1.9e5,rho=5.06e4,X=1e-3,Y3=1e-4,Z=.12,stiff=3.1e-11;   // X, Y3 large enough for clean differences
   MetalGroupDefinition one,two;std::vector<MetalGroupSpecies> all,a,b;double fa=0,fb=0;
   for(std::size_t k=0;k<gs98_metals.size();++k){const auto& m=gs98_metals[k];all.push_back({m.mass_number,m.charge,m.fraction});
     (k<5?a:b).push_back({m.mass_number,m.charge,m.fraction});(k<5?fa:fb)+=m.fraction;}
   for(auto& x:a)x.weight/=fa;for(auto& x:b)x.weight/=fb;one.groups={all};two.groups={a,b};
   const double ref=ScreenedCollisionTransport::screening_length(T,rho,X,Y3,Z,stiff,true);
   const auto g1=ScreenedCollisionTransport::group_screening(T,rho,X,Y3,{Z},one,stiff,true);
   const auto g2=ScreenedCollisionTransport::group_screening(T,rho,X,Y3,{Z*fa,Z*fb},two,stiff,true);
   check(std::abs(g1.length/ref-1)<1e-14,"pattern group screening equals production",g1.length/ref-1);
   check(std::abs(g2.length/ref-1)<1e-14,"split pattern screening equals production",g2.length/ref-1);
   // departure: move 10% of group a (light metals) into group b (heavier)
   const std::vector<double> zd{Z*fa*.9,Z*fb+Z*fa*.1};
   const auto gd=ScreenedCollisionTransport::group_screening(T,rho,X,Y3,zd,two,stiff,true);
   check(std::abs(gd.length/ref-1)>1e-6,"group departure changes screening",gd.length/ref-1);
   double worst=0;
   for(std::size_t v=0;v<4;++v){if(v==0&&X==0)continue;
     std::vector<double> zp=zd,zm=zd;double Xp=X,Xm=X,Yp=Y3,Ym=Y3;double h;
     if(v==0){h=1e-4*X;Xp+=h;Xm-=h;}else if(v==1){h=1e-4*Y3;Yp+=h;Ym-=h;}else{h=1e-6*zd[v-2];zp[v-2]+=h;zm[v-2]-=h;}
     const auto p=ScreenedCollisionTransport::group_screening(T,rho,Xp,Yp,zp,two,stiff,true);
     const auto m=ScreenedCollisionTransport::group_screening(T,rho,Xm,Ym,zm,two,stiff,true);
     const double fd=(std::log(p.length)-std::log(m.length))/(2*h),an=gd.partials[v];
     const double fdn=(p.electron_density-m.electron_density)/(2*h);
     worst=std::max({worst,std::abs(fd-an)/std::max(std::abs(an),1e-3),std::abs(fdn-gd.dne[v])/gd.electron_density});}   // dn_e scaled by n_e (cancellation-limited for z/A near 1/2)
   {const auto p=ScreenedCollisionTransport::group_screening(T,rho,X,Y3,zd,two,stiff*(1+1e-6),true);
    const auto m=ScreenedCollisionTransport::group_screening(T,rho,X,Y3,zd,two,stiff*(1-1e-6),true);
    worst=std::max(worst,std::abs((std::log(p.length)-std::log(m.length))/(std::log1p(1e-6)-std::log1p(-1e-6))-gd.ln_stiffness));}
   check(worst<1e-6,"group screening partials match finite differences",worst);
   std::printf("group screening: pattern %.3e split %.3e departure %.4e fd %.2e\n",g1.length/ref-1,g2.length/ref-1,gd.length/ref-1,worst);}
  std::printf("metal group transport: failures %d\n",failures);return failures?1:0;
}

// Private checks of the independent metal-group collision kernel: Differential partials vs central differences,
// one group vs the production bulk-metal derivatives, identical groups symmetric. Needs EMBER_COLLISIONS (table path).
#include "ember/collision_transport.hpp"
#include "ember/gs98_mixture.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
using namespace ember;
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
double scaled(double a,double b,double s){return std::abs(a-b)/s;}
int main(){
  const char* path=std::getenv("EMBER_COLLISIONS");if(!path){std::cout<<"metal groups: skipped (EMBER_COLLISIONS unset)\n";return 0;}
  ScreenedCollisionTransport ct(path);
  struct St{double T,rho,X,Y3,Z,L;};
  const St st[]={{2.07e5,5.06e4,2.1e-8,9.5e-15,.136,3.1e-10},{2.06e5,3.3e4,2e-7,1.6e-12,.042,3.6e-10},{9e5,2e3,1e-3,1e-5,.02,2e-9}};
  double worstD=0,worstBulk=0,worstSym=0;
  for(const auto& s:st){
    MetalGroupSpec spec;spec.groups={{0,1,2},{3},{17},{}};for(std::size_t k=0;k<gs98_metals.size();++k)if(k>3&&k!=17)spec.groups[3].push_back(k);
    spec.trace_from=3;spec.trace.push_back({1.1e-6*s.Z,207.3,54.});
    std::vector<double> Zg;const auto def0=metal_group_definition(spec,s.Z,Zg);
    auto def=def0;def.first_trace=def.groups.size();   // no direct grid: trace pairs must stay in table for this check
    std::vector<MetalGroupSpecies> pb=def.groups.back();def.groups.pop_back();def.groups.push_back(pb);
    // drop Pb (beyond-table pairs) for the derivative check; keep 4 pattern groups
    def.groups.pop_back();Zg.pop_back();
    const auto d=ct.metal_groups_derivatives(s.T,s.rho,s.X,s.Y3,Zg,s.L,def);
    const std::size_t n=d.value.mobility.size(),G=Zg.size();
    auto eval=[&](int k,double h){double T=s.T,rho=s.rho,X=s.X,Y3=s.Y3,L=s.L;auto z=Zg;
      if(k==0)T*=std::exp(h);else if(k==1)rho*=std::exp(h);else if(k==2)X+=h;else if(k==3)Y3+=h;else if(k<4+(int)G)z[k-4]+=h;else L*=std::exp(h);
      return ct.metal_groups_eval(T,rho,X,Y3,z,L,def);};
    for(int k=0;k<(int)(4+G+1);++k){
      if((k==2&&s.X<1e-6)||(k==3&&s.Y3<1e-6))continue;   // central differences need positive fractions
      const double h=k<2||k==(int)(4+G)?1e-5:(k==2?s.X*1e-4:(k==3?s.Y3*1e-4:Zg[k-4]*1e-4));
      const auto p=eval(k,h),m=eval(k,-h);
      for(std::size_t a=0;a<n;++a)for(std::size_t b=0;b<n;++b){
        const double fd=(p.mobility[a][b]-m.mobility[a][b])/(2*h);
        const double sc=std::sqrt(std::abs(d.value.mobility[a][a]*d.value.mobility[b][b]))/std::max({std::abs(Zg[0]),1e-3});
        worstD=std::max(worstD,scaled(fd,d.partials[k].mobility[a][b],sc*1e3));}
    }
    // one group vs production bulk derivatives
    MetalGroupSpec one;one.groups.resize(1);for(std::size_t k=0;k<gs98_metals.size();++k)one.groups[0].push_back(k);
    std::vector<double> z1;const auto d1def=metal_group_definition(one,s.Z,z1);
    const auto g1=ct.metal_groups_derivatives(s.T,s.rho,s.X,s.Y3,z1,s.L,d1def);
    const auto bd=ct.bulk_metal_derivatives(s.T,s.rho,s.X,s.Y3,s.Z,s.L);
    std::vector<int> map;for(int k=0;k<2;++k)if(bd.value.active_species[k])map.push_back(k);map.push_back(2);map.push_back(3);
    const int kmap[6]={0,1,2,3,4,5};   // bulk: lnT,lnrho,X,Y3,Z,lnL ; groups: lnT,lnrho,X,Y3,Z_1,lnL
    for(int k=0;k<6;++k){if(!bd.defined[k])continue;
      for(size_t a=0;a<map.size();++a)for(size_t b=0;b<map.size();++b){
        const double sc=std::sqrt(std::abs(bd.value.mobility[map[a]][map[a]]*bd.value.mobility[map[b]][map[b]]));
        worstBulk=std::max(worstBulk,scaled(g1.partials[kmap[k]].mobility[a][b],bd.partials[k].mobility[map[a]][map[b]],std::max(sc,std::abs(bd.partials[k].mobility[map[a]][map[b]]))));}}
    // identical groups: split the Fe group into two identical halves -> symmetric partials
    auto sdef=def;auto zs=Zg;sdef.groups.insert(sdef.groups.begin()+3,sdef.groups[2]);zs[2]*=.5;zs.insert(zs.begin()+3,zs[2]);
    const auto sd=ct.metal_groups_derivatives(s.T,s.rho,s.X,s.Y3,zs,s.L,sdef);const std::size_t lt=sd.value.light;
    const double sc=std::abs(sd.value.mobility[lt+2][lt+2]);
    worstSym=std::max({worstSym,scaled(sd.value.mobility[lt+2][lt+2],sd.value.mobility[lt+3][lt+3],sc),
                       scaled(sd.value.transport_enthalpy[lt+2],sd.value.transport_enthalpy[lt+3],std::abs(sd.value.energy_scale))});
  }
  // Missing drag is refused by default and only omitted in the explicit diagnostic mode.
  {MetalGroupSpec spec;spec.groups={{}};for(std::size_t k=0;k<gs98_metals.size();++k)spec.groups[0].push_back(k);
   // Synthetic charge 300: its self pair (log10 strength ~6.4) lies beyond the ion6 table extension (6) and the direct
   // grid at this state, so the missing-drag refusal is exercised (Pb, ~5.2, is now covered by the table).
   spec.trace_from=0;spec.trace.push_back({1.5e-7,207.3,300.});std::vector<double> z;
   auto def=metal_group_definition(spec,.136,z);bool refused=false;
   try{(void)ct.metal_groups_eval(2.07e5,5.06e4,2.1e-8,9.5e-15,z,3.1e-10,def);}catch(const std::exception&){refused=true;}
   check(refused,"missing trace drag refused by default",0);
   def.omit_missing_trace_drag=true;const auto r=ct.metal_groups_eval(2.07e5,5.06e4,2.1e-8,9.5e-15,z,3.1e-10,def);
   check(r.omitted_trace_pairs>0,"diagnostic mode reports omitted pairs",r.omitted_trace_pairs);}
  std::printf("metal groups: Differential vs central differences %.2e, one group vs bulk derivatives %.2e, identical groups %.2e\n",worstD,worstBulk,worstSym);
  check(worstD<1e-6,"partials vs central differences",worstD);
  check(worstBulk<1e-12,"one-group derivatives vs production bulk",worstBulk);
  check(worstSym<1e-12,"identical groups symmetric",worstSym);
  std::printf("failures %d\n",failures);return failures?1:0;
}

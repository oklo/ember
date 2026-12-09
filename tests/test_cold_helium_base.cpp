#include <string>
// Checks of the cold dense-He base and its optional join to the production EOS.
// References: Ember's Fermi-Dirac IdealEos (electrons) and the pinned eos22.f EXCOR7 (exchange-correlation,
// values below from EOSFI22 minus its separately probed ion and screening parts). The join checks need the
// production family: set EMBER_COLD_HELIUM_FAMILY to its path, otherwise they are skipped.
#include "ember/cold_helium_base.hpp"
#include "ember/constants.hpp"
#include "ember/eos.hpp"
#include "ember/eos_variable_metal.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/ion_phase.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
Composition comp(double X,double Y3,double Z){auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;
  c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;return c;}
}
int main(){
  {
   // The shared metal qualifier also controls optional dilute-proton
   // quantum admission. Exercise that route with the occupied phase response.
   ColdHeliumOptions o;o.mixture_phase=true;o.deep_solid=true;
   o.liquid_continuation_gamma=200;o.trace_quantum_extension=true;
   o.cold_trace_hydrogen=true;o.dilute_hydrogen_band=true;
   for(double X:{2e-6,9e-6,9e-5}) {
     const auto c=comp(X,1e-8,1e-4);const double rho=2303.;
     const double lnne=std::log(rho*c.mu_elec_inv()/constants::amu);
     const double T=33000.*detail::ioffe::plasma(std::log(33000.),lnne,1.,1.).tpt/14.;
     const auto before=comp(X,1e-8,1e-9);
     const auto a=helmholtz_response(T,rho,cold_helium_material_jets(T,rho,c,1,o)[0]).state;
     const auto b=helmholtz_response(T,rho,cold_helium_material_jets(T,rho,before,1,o)[0]).state;
     const double error=std::max({std::abs(a.P/b.P-1),std::abs(a.E/b.E-1),std::abs(a.cv/b.cv-1)});
     check(a.cv>0 && error<1e-3,"dilute-proton extension keeps trace-metal thermal effects small",error);
   }
  }
  {
   ColdHeliumOptions o;o.dense_transition=true;o.hydrogen_layer=true;
   o.mixture_phase=true;o.deep_solid=true;o.liquid_continuation_gamma=200.;
   o.bc22_proton_extension=true;o.proton_exchange_extension=true;
   o.warm_liquid_mixture_coupling=true;o.phase_liquid_gamma=600.;
   for(auto state:{std::array<double,4>{2e5,958.9,.9187,.05036},
                   std::array<double,4>{3e5,958.9,.8661,.07544}}) {
     const auto material=comp(state[2],state[3],1e-4);
     bool admitted=true;
     try{dense_hhe_transition_validate(state[0],state[1],material,o);}
     catch(const std::domain_error&){admitted=false;}
     check(admitted,"dense join admits its trace-metal envelope",state[0]);
     bool refused=false;
     try{dense_hhe_transition_validate(state[0],state[1],comp(state[2],state[3],1.01e-4),o);}
     catch(const std::domain_error&){refused=true;}
     check(refused,"dense join retains the new finite metal bound",state[0]);
   }
   for(auto state:{std::array<double,4>{50000,100,.99,.003},
                   std::array<double,4>{10001,24,.9998,1e-9}}) {
     bool admitted=true;
     try{hydrogen_layer_validate(state[0],state[1],comp(state[2],state[3],1e-4),o);}
     catch(const std::domain_error&){admitted=false;}
     check(admitted,"H layer shares the finite trace-metal admission",state[0]);
   }
  }
  {ColdHeliumOptions o;
   for(int kind=0;kind<3;++kind){auto c=comp(.01,1e-4,.02);
     if(kind==0){c.X[0]=-1e-4;c.X[2]+=.0101;}
     if(kind==1)c.X[2]=std::numeric_limits<double>::quiet_NaN();
     if(kind==2)c.X[2]-=.01;
     bool rejected=false;
     try{cold_helium_validate(6e5,2e4,c,o);}catch(const std::domain_error&){rejected=true;}
     check(rejected,"invalid composition rejected",kind);}}
  const double per=4*constants::amu/constants::kB;
  // 1. Electrons against exact Fermi-Dirac electrons (IdealEos minus ideal ions and radiation).
  {IdealEos ideal;double wp=0,wc=0;
   for(double rho:{3e3,1e4,1e5})for(double T:{3e5,4.5e5,6e5}){
     auto c=comp(0,0,0);const auto j=cold_helium_component_jet(0,T,rho,c);const auto s=ideal.eval(T,rho,c);
     const double ni=rho/(4*constants::amu),ar=constants::a_rad;
     const double Pe=s.P-ni*constants::kB*T-ar*std::pow(T,4)/3,Ee=s.E-1.5*ni*constants::kB*T/rho-ar*std::pow(T,4)/rho;
     const double cve=s.cv-1.5*ni*constants::kB/rho-4*ar*std::pow(T,3)/rho;
     wp=std::max({wp,std::abs(rho*T*j[0][1]/Pe-1),std::abs(-T*j[1][0]/Ee-1)});
     wc=std::max(wc,std::abs((-j[1][0]-j[2][0])-cve)*per);}
   check(wp<1e-6,"electron P and E vs Fermi-Dirac",wp);
   check(wc<1e-3,"electron heat capacity vs Fermi-Dirac (k per ion)",wc);}
  // Low-density degenerate electrons: compare kinetic energy with direct
  // momentum integration and check density derivatives near the series join.
  {ColdHeliumOptions o;o.minimum_density=10.;o.max_mixture_hydrogen=1.;o.max_helium_gamma=600.;
   o.bc22_proton_extension=true;o.proton_exchange_extension=true;
   const auto c=comp(1,0,0);double energy_error=0,derivative_error=0;
   constexpr long double me=9.1093837015e-28L,light=2.99792458e10L,hbar=1.054571817e-27L;
   const long double pi=std::acos(-1.L);
   for(double rho:{10.1,12.,20.,100.,950.,1000.,2000.}) {
     constexpr double T=30000.,h=1e-4;
     const auto f=cold_helium_component_jet(0,T,rho,c,o);
     const auto plus=cold_helium_component_jet(0,T,rho*std::exp(h),c,o);
     const auto minus=cold_helium_component_jet(0,T,rho*std::exp(-h),c,o);
     const long double n=rho/constants::amu,x=hbar/(me*light)*std::cbrt(3*pi*pi*n);
     long double integral=0;constexpr int steps=512;
     for(int i=0;i<=steps;++i){const long double u=x*i/steps;
       integral+=(i==0||i==steps?1:(i%2?4:2))*u*u*u*u/(std::sqrt(1+u*u)+1);}
     integral*=x/(3*steps);
     const double reference=static_cast<double>(n*me*light*light/rho*3*integral/(x*x*x));
     const double kinetic=.5*T*(f[2][0]-f[1][0]);
     energy_error=std::max(energy_error,std::abs(kinetic/reference-1));
     for(int k=0;k<3;++k)derivative_error=std::max(derivative_error,
       std::abs((plus[0][k]-minus[0][k])/(2*h)-f[0][k+1])/std::abs(f[0][1]));
   }
   check(energy_error<2e-8,"small-momentum electron energy vs quadrature",energy_error);
   check(derivative_error<5e-7,"small-momentum electron density derivatives",derivative_error);}
  // 2. Exchange-correlation per ion (k units) vs EOSFI22: T, rho, f, u, p.
  {const double ref[][5]={{1.5e5,3e3,-16.439430,-16.440649,-5.367333},{3e5,1e4,-12.189379,-12.190182,-3.998982},
     {6e5,1e5,-13.005405,-13.005587,-4.293405}};double w=0;
   for(const auto& r:ref){const auto j=cold_helium_component_jet(1,r[0],r[1],comp(0,0,0));const double s=4/constants::R_gas;
     w=std::max({w,std::abs(j[0][0]*s-r[2]),std::abs(-j[1][0]*s-r[3]),std::abs(j[0][1]*s-r[4])});}
   // Published eq. A.1 constants and exact theta = T/T_F vs eos22.f single-precision literals (0.543 r_s/Gamma_e): ~1e-5 k.
   check(w<3e-5,"exchange-correlation vs EXCOR7",w);}
  // 3. Third-order and composition consistency of the base.
  {const auto c=comp(2e-4,2e-6,1e-5);double w3=0,wx=0;
   for(double T:{3e5,4e5,6e5}){const double rho=1.5e4,h=1e-4;
     const auto m=cold_helium_material_jets(T,rho,c,10),tp=cold_helium_material_jets(T*std::exp(h),rho,c,10),
         tm=cold_helium_material_jets(T*std::exp(-h),rho,c,10),rp=cold_helium_material_jets(T,rho*std::exp(h),c,10),
         rm=cold_helium_material_jets(T,rho*std::exp(-h),c,10);
     const double sc=std::abs(m[0][0][0]);
     for(int i=0;i<3;++i)for(int j=0;i+j<=2;++j)if(i+j==2){
       w3=std::max(w3,std::abs((tp[0][i][j]-tm[0][i][j])/(2*h)-m[0][i+1][j])/sc);
       w3=std::max(w3,std::abs((rp[0][i][j]-rm[0][i][j])/(2*h)-m[0][i][j+1])/sc);}
     const double hx=1e-6;const double fd=(cold_helium_material_jets(T,rho,comp(2e-4+hx,2e-6,1e-5),1)[0][0][0]
         -cold_helium_material_jets(T,rho,comp(2e-4-hx,2e-6,1e-5),1)[0][0][0])/(2*hx);
     wx=std::max(wx,std::abs(fd-m[1][0][0])/std::abs(m[1][0][0]));}
   check(w3<1e-7,"base third-order entries vs differences",w3);
   check(wx<1e-6,"base H composition gradient vs difference",wx);}
  // 5. Guards.
  {auto throws=[](auto f){try{f();return false;}catch(const std::domain_error&){return true;}};
   check(throws([&]{cold_helium_material_jets(3e5,1.5e4,comp(.21,0,0),1);}),"composition gate",0);
   check(throws([&]{cold_helium_material_jets(3e5,500,comp(0,0,0),1);}),"pressure-ionization density floor",0);
   // The Sommerfeld electron approximation is never used silently outside kT/eps_F <= 0.05.
   check(throws([&]{cold_helium_material_jets(2.5e6,1e3,comp(0,0,0),1);}),"electron degeneracy guard",0);}
  // 8. Join (needs the production family).
  {ColdHeliumOptions o;o.mixture_phase=true;
   std::array<HelmholtzJet,10> reference{};reference[0][0][0]=42.;int calls=0;
   ColdHeliumTable source=[&](double,double,const Composition&,std::size_t){++calls;return reference;};
   for(double x:{.21,.20,.199999,.10,.001})for(double r:{10.,500.,1000.}) {
     const auto c=comp(x,.001,.02);
     check(cold_helium_joined_jets(source,3e5,r,c,10,o)==reference,"dilute envelope uses only its source",r);
     check(cold_helium_solid_response(3e5,r,c,o)==std::array<double,6>{},"dilute envelope has no dense phase weight",r);
   }
   check(calls==15,"zero density weight avoids cold anchors",calls);}
  // The optional dense overlap carries continuous third derivatives at
  // both thermal and density edges. An independent source offset exercises
  // the join, its alignment and entropy fade without a large table fixture.
  {auto o=enriched_core_options(ColdHeliumOptions{});o.alignment_entropy_fade=1.;
   const auto c=comp(1e-4,2e-5,.24);
   auto source_options=o;source_options.minimum_density=1e3;
   ColdHeliumTable source=[&](double T,double rho,const Composition& x,std::size_t n) {
     auto j=cold_helium_material_jets(T,rho,x,n,source_options);
     const double t=std::log(T),r=std::log(rho),a=1e3;
     j[0][0][0]+=a*r*t*t;j[0][1][0]+=2*a*r*t;j[0][2][0]+=2*a*r;
     j[0][0][1]+=a*t*t;j[0][1][1]+=2*a*t;j[0][2][1]+=2*a;
     return j;
   };
   std::array<double,2> errors{};
   for(std::size_t scale=0;scale<2;++scale) {
    const double h=scale?1e-6:1e-5;
    for(double T:{8.1e5,1.1e6,3e6,4e6,5e6})for(double rho:{3e4,3.25e4,3.5e4,4e4}) {
     const auto a=cold_helium_joined_jets(source,T,rho,c,4,o);
     for(int axis=0;axis<2;++axis) {
       const auto plus=cold_helium_joined_jets(source,T*std::exp(axis==0?h:0),rho*std::exp(axis==1?h:0),c,4,o);
       const auto minus=cold_helium_joined_jets(source,T*std::exp(axis==0?-h:0),rho*std::exp(axis==1?-h:0),c,4,o);
       for(unsigned k=0;k<4;++k)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j+(k?1:0)<=2;++j) {
         const double exact=a[k][i+(axis==0)][j+(axis==1)];
         errors[scale]=std::max(errors[scale],std::abs((plus[k][i][j]-minus[k][i][j])/(2*h)-exact)/(constants::R_gas+std::abs(exact)));
       }
     }
   }
   }
   // A C3 edge has a finite fourth-derivative jump, so this centered
   // derivative of the second derivative converges linearly exactly there.
   check(errors[1]<2e-4 && errors[1]<.2*errors[0],
       "enriched-core third derivatives converge across exact join edges",errors[1]);
   bool refused=false;
   enriched_core_validate(enriched_core_minimum_temperature,4e4,c,o);
   try{enriched_core_validate(7.9e5,4e4,c,o);}catch(const std::domain_error&){refused=true;}
   check(refused,"unassessed cold enriched core remains excluded",0);
   enriched_core_validate(9e5,1e4,c,o);
   check(o.third_derivative_join && !ColdHeliumOptions{}.third_derivative_join,
       "original joins keep their default polynomial",0);
  }
  // Cold hydrogen joins: independent source with known derivatives, no external tables.
  {ColdHeliumOptions o;o.dense_transition=true;o.hydrogen_layer=true;
   o.maximum_hydrogen_quantum=6.;o.reduced_hydrogen_anharmonic=true;
   ColdHeliumTable source=[](double T,double rho,const Composition&,std::size_t) {
     std::array<HelmholtzJet,10> j{};
     j[0][0][0]=constants::R_gas*(std::log(rho)-1.5*std::log(T));
     j[0][1][0]=-1.5*constants::R_gas;j[0][0][1]=constants::R_gas;return j;
   };
   const auto c=comp(.999,1e-6,0);double worst=0;
   for(double T:{32000.,50000.,72000.,80000.,88000.})for(double rho:{15.5,18.,21.,100.}) {
     const double h=1e-5;const auto a=hydrogen_layer_jets(source,T,rho,c,10,o);
     for(int axis=0;axis<2;++axis) {
       const auto plus=hydrogen_layer_jets(source,T*std::exp(axis==0?h:0),rho*std::exp(axis==1?h:0),c,10,o);
       const auto minus=hydrogen_layer_jets(source,T*std::exp(axis==0?-h:0),rho*std::exp(axis==1?-h:0),c,10,o);
       for(unsigned k=0;k<4;++k)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j+(k?1:0)<=2;++j) {
         const double v=a[k][i+(axis==0)][j+(axis==1)];
         worst=std::max(worst,std::abs((plus[k][i][j]-minus[k][i][j])/(2*h)-v)/(constants::R_gas+std::abs(v)));
       }
     }
   }
   check(worst<1e-4,"H-layer joined derivatives",worst);
   for(auto point:std::array<std::array<double,2>,3>{{{95000.,100.},{50000.,10.},{25000.,650.}}}) {
     const auto rich=comp(.2,0,.02);
     check(hydrogen_layer_jets(source,point[0],point[1],rich,10,o)==source(point[0],point[1],rich,10),
           "H-layer preserves other EOS regions",point[0]);
   }
   auto rejected=[&](double T,double rho,const Composition& x) {
     try{(void)hydrogen_layer_jets(source,T,rho,x,10,o);return false;}catch(const std::domain_error&){return true;}
   };
   check(rejected(9999.,24.,c),"H-layer temperature limit",0);
   check(rejected(12000.,24.,comp(.9989,1e-6,0)),"colder H-layer composition limit",0);
   check(rejected(12000.,19.99,c),"colder H-layer density overlap excluded",0);
   check(rejected(12000.,100.01,c),"colder H-layer upper density limit",0);
   check(rejected(50000.,100.,comp(.9,0,0)),"H-layer pressure-ionization composition limit",0);
   check(rejected(50000.,100.,comp(.999,0,2e-4)),"H-layer metal limit",0);
   auto phase_layer=o;phase_layer.mixture_phase=true;phase_layer.deep_solid=true;
   phase_layer.liquid_continuation_gamma=200.;
   for(double T:{18000.,22000.,26000.,30000.,34000.})for(double rho:{22.,100.})
     check(std::isfinite(hydrogen_layer_jets(source,T,rho,c,1,phase_layer)[0][0][0]),"H-layer cold admission",T);
   auto colder=phase_layer;colder.bc22_proton_extension=true;colder.proton_exchange_extension=true;
   colder.warm_liquid_mixture_coupling=true;colder.phase_liquid_gamma=600.;
   for(double T:{10001.,12000.,13999.,14001.,15000.,16000.})for(double rho:{24.,28.,35.,75.}) {
     const double h=1e-5;const auto a=hydrogen_layer_jets(source,T,rho,c,4,colder);
     double error=0;
     for(int axis=0;axis<2;++axis) {
       const auto plus=hydrogen_layer_jets(source,T*std::exp(axis==0?h:0),rho*std::exp(axis==1?h:0),c,4,colder);
       const auto minus=hydrogen_layer_jets(source,T*std::exp(axis==0?-h:0),rho*std::exp(axis==1?-h:0),c,4,colder);
       for(unsigned k=0;k<4;++k)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j+(k?1:0)<=2;++j) {
         const double v=a[k][i+(axis==0)][j+(axis==1)];
         error=std::max(error,std::abs((plus[k][i][j]-minus[k][i][j])/(2*h)-v)/(constants::R_gas+std::abs(v)));
       }
     }
     check(error<1e-4,"colder H-layer thermal/density and composition response derivatives",error);
   }
   auto previous=colder;previous.hydrogen_layer_min_T=14000.;
   for(double T:{14000.,16000.,30000.,80000.})for(double rho:{24.,35.,75.})
     check(hydrogen_layer_jets(source,T,rho,c,4,colder)==hydrogen_layer_jets(source,T,rho,c,4,previous),
           "H-layer extension preserves previous material",T);
   check(rejected(18000.,100.,c),"H-layer preserves liquid-only helium coupling bound",0);
   ColdHeliumTable masked=[](double,double,const Composition&,std::size_t)->std::array<HelmholtzJet,10> {
     throw std::domain_error("masked anchor");
   };
   bool refused=false;try{hydrogen_layer_jets(masked,50000.,100.,c,1,o);}catch(const std::domain_error&){refused=true;}
   check(refused,"H-layer never substitutes for a masked anchor",0);
  }
  if(const char* path=std::getenv("EMBER_COLD_HELIUM_FAMILY")){
    VariableMetalHelmholtzEos production(path,HelmholtzTableEos::Mixture::allow_documented_proxy,
        VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,std::nullopt,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
    const ColdHeliumTable table=[&](double T,double r,const Composition& x,std::size_t n){return production.material_jets(T,r,x,n);};
    {ColdHeliumOptions o;
     VariableMetalHelmholtzEos joined(path,HelmholtzTableEos::Mixture::allow_documented_proxy,
         VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,o,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
     double derivative=0,inversion=0;
     for(double X:{.199999,.15,.03,.001})for(double T:{3.5e5,6e5}) {
       const auto c=comp(X,.001,.02);
       for(double r:{50.,300.,999.}) {
         check(joined.material_jets(T,r,c,10)==production.material_jets(T,r,c,10),
               "physical dilute envelope unchanged across X=0.2",r);
         joined.validate_composition_domain(T,r,c);
       }
       for(double r:{1000.1,1200.,1800.,2600.,2999.9}) {
         const auto a=joined.material_jets(T,r,c,10);const double h=1e-5;
         const auto plus=joined.material_jets(T,r*std::exp(h),c,10),minus=joined.material_jets(T,r*std::exp(-h),c,10);
         for(unsigned k=0;k<10;++k)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j+(k==0?0:k<4?1:2)<=2;++j) {
           const double v=a[k][i][j+1];
           derivative=std::max(derivative,std::abs((plus[k][i][j]-minus[k][i][j])/(2*h)-v)
               /(constants::R_gas+std::abs(v)));
         }
         const auto s=joined.eval(T,r,c);joined.validate_composition_domain(T,r,c);
         const double guess=r<1100?999.:(r>2900?3001.:r*1.001);
         inversion=std::max(inversion,std::abs(joined.rho_from_PT(T,s.P,c,guess)/r-1));
       }
       for(double r:{999.9,3000.1}) {
         const auto s=joined.eval(T,r,c);
         inversion=std::max(inversion,std::abs(joined.rho_from_PT(T,s.P,c,r<1000?1000.1:2999.9)/r-1));
       }
     }
     check(derivative<2e-5,"cold He density-join derivatives",derivative);
     check(inversion<1e-9,"pressure inversion crosses cold He density joins",inversion);
     std::cout<<"cold He density-join derivative error "<<derivative<<", inversion error "<<inversion<<'\n';}
    const auto c=comp(6.5e-5,3.3e-7,1.2e-4);const double rho=1.4e4;ColdHeliumOptions o;
    auto b=cold_helium_material_jets(o.join_cold,rho,c);const auto g=cold_helium_alignment_jets(table,o.join_cold,rho,c);
    const auto jc=cold_helium_joined_jets(table,o.join_cold,rho,c),t2=table(o.join_hot,rho,c,10),
        jh=cold_helium_joined_jets(table,o.join_hot*(1-1e-12),rho,c);
    double wedge=0,wanchor=0;
    for(int k=0;k<10;++k)for(int i=0;i<4;++i)for(int j=0;i+j+(k==0?0:k<4?1:2)<=3;++j){
      wedge=std::max(wedge,std::abs(jc[k][i][j]-b[k][i][j]-g[k][i][j])/(1+std::abs(jc[k][i][j])));
      wedge=std::max(wedge,std::abs(jh[k][i][j]-t2[k][i][j])/(1+std::abs(t2[k][i][j])));}
    for(double T:{o.join_cold,o.join_hot}){auto bb=cold_helium_material_jets(T,rho,c);
      const auto gg=cold_helium_alignment_jets(table,T,rho,c);const auto tt=table(T,rho,c,10);
      for(int k=0;k<10;++k)for(int j=0;j+(k==0?0:k<4?1:2)<=3;++j)
        wanchor=std::max(wanchor,std::abs(bb[k][0][j]+gg[k][0][j]-tt[k][0][j])/(1+std::abs(tt[k][0][j])));}
    check(wedge<1e-6,"join continuity at window edges",wedge);
    check(wanchor<1e-9,"alignment reproduces the table at both anchors",wanchor);
    // Default (production quantum term on trace H): supported down to T_p,H/T = 4, about 2.3e5 K at 2.8e4 g/cc.
    int bad=0;for(double r:{7e3,1.4e4,2.8e4})for(int i=0;i<=600;++i){const double T=2.5e5*std::pow(2e6/2.5e5,i/600.);
      try{(void)helmholtz_response(T,r,cold_helium_joined_jets(table,T,r,c,1)[0]);}catch(const std::exception&){++bad;}}
    check(bad==0,"joined responses stable from 2.5e5 to 2e6 K",bad);
    // Composition join in X: jets (all channels) vs central differences of lower-order entries, inside both blends.
    ColdHeliumOptions mix;
    {double wfd=0;const double h=1e-6;
     for(double T:{4.3e5,6e5})for(double X:{.015,.03,.045}){
       auto at=[&](double x,double y3,double z){return cold_helium_joined_jets(table,T,3e3,comp(x,y3,z),10,mix);};
       const double y=2e-4,z=1e-4,hz=1e-6;const auto m=at(X,y,z),xp=at(X+h,y,z),xm=at(X-h,y,z),zp=at(X,y,z+hz),zm=at(X,y,z-hz);
       auto rel=[&](double fd,double v){return std::abs(fd-v)/(1e-2*std::abs(m[0][1][0])+std::abs(v));};
       for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j){
         wfd=std::max(wfd,rel((xp[0][i][j]-xm[0][i][j])/(2*h),m[1][i][j]));
         if(i+j<=1){wfd=std::max(wfd,rel((xp[1][i][j]-xm[1][i][j])/(2*h),m[4][i][j]));
                    wfd=std::max(wfd,rel((zp[1][i][j]-zm[1][i][j])/(2*hz),m[6][i][j]));}}}
     check(wfd<1e-5,"X-joined composition channels vs differences",wfd);}
    // The optional EOS join: one potential for eval, forces and heat; production unchanged at w=0.
    {const ColdHeliumOptions jo=mix;VariableMetalHelmholtzEos joined(path,HelmholtzTableEos::Mixture::allow_documented_proxy,
        VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,jo,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
     const auto hot=comp(.21,1e-3,1e-6);double same=0;
     for(auto [T,r]:{std::pair{4.2e5,2.4e3},std::pair{9e5,2e4}}){
       const auto a=joined.eval_with_derivatives(T,r,hot).state,reference=production.eval_with_derivatives(T,r,hot).state;
       same=std::max({same,std::abs(a.P-reference.P),std::abs(a.cv-reference.cv)});}
     check(same==0,"joined EOS identical to production at zero join weight",same);
     const auto core=comp(1e-5,1e-8,.01);const auto s=joined.eval_with_derivatives(3.5e5,2e4,core).state;
     check(s.P>0&&s.cv>0,"joined EOS evaluates below the table window",s.cv);
     const auto pot=joined.composition_potential(3.5e5,2e4,core);const auto heat=joined.composition_heat(3.5e5,2e4,core);
     check(std::isfinite(pot.gradient[0]+pot.hessian[0][0]+heat.exchange_enthalpy[0]+heat.enthalpy_partials[2][4]),
         "joined forces and heat finite",0);}
    // The transition extends the same EOS. Its derivatives, forces, heat and pressure inversion
    // must agree with the joined potential, including both density and temperature overlaps.
    {ColdHeliumOptions options;options.mixture_phase=true;options.liquid_continuation_gamma=200;
     VariableMetalHelmholtzEos core(path,HelmholtzTableEos::Mixture::allow_documented_proxy,
        VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,options,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
     options.dense_transition=true;
     VariableMetalHelmholtzEos joined(path,HelmholtzTableEos::Mixture::allow_documented_proxy,
        VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,options,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
     // Joining two stable sources must not create artificial H/He separation.
     // Check the H/He3 chemical-potential matrix at fixed T and P, including
     // ideal mixing and the density response. The former narrow X overlap
     // made its smallest eigenvalue negative in these transition layers.
     {double least=std::numeric_limits<double>::infinity();
      for(double T:{1.2e5,1.8e5,2.4e5,6e5})for(double density:{1100.,2000.})
        for(double y3:{.001,.14})for(double x:{.005,.015,.03,.04,.06,.10,.15,.19,.20}) {
          const auto mixture=comp(x,y3,1e-10);
          const auto p=joined.composition_potential(T,density,mixture);
          const auto j=joined.material_jets(T,density,mixture,10);
          const auto e=joined.eval(T,density,mixture);
          double h[2][2];
          for(unsigned a=0;a<2;++a)for(unsigned column=0;column<2;++column)
            h[a][column]=(p.hessian[a][column]-p.dgradient_dlnRho[a]*density*T*j[1+column][0][1]
                /(e.P*e.chiRho))/constants::R_gas;
          least=std::min(least,.5*(h[0][0]+h[1][1]-std::hypot(h[0][0]-h[1][1],2*h[0][1])));
        }
      check(least>0,"H/He composition join stays convex at fixed pressure",least);}
     {
       double worst=0,thermal=0;double least=1e300;
       for(double temperature:{1.2e5,1.8e5,1.908e5,2e5,2.5e5,3e5})
         for(auto anchor:{std::array{958.9,.8661,.07544},std::array{1063.,.7809,.07566},std::array{1149.8,.6595,.08913},std::array{1049.,.8242,.1337}}) {
           const double density=anchor[0];
           const auto envelope=comp(anchor[1],anchor[2],1e-4),trace=comp(anchor[1],anchor[2],1e-9);
           const auto a=joined.eval(temperature,density,envelope),reference=joined.eval(temperature,density,trace);
           worst=std::max({worst,std::abs(a.P/reference.P-1),std::abs(a.E/reference.E-1),std::abs(a.cv/reference.cv-1)});
           check(a.cv>0&&a.chiRho>0,"trace-metal join keeps positive thermal response",a.cv);
           const double h=1e-5;
           const auto up=joined.eval(temperature*std::exp(h),density,envelope),dn=joined.eval(temperature*std::exp(-h),density,envelope);
           thermal=std::max(thermal,std::abs((up.E-dn.E)/(2*h*temperature*a.cv)-1));
           const auto p=joined.composition_potential(temperature,density,envelope);
           double H[2][2];
           for(unsigned row=0;row<2;++row)for(unsigned col=0;col<2;++col)
             H[row][col]=(p.hessian[row][col]-density*temperature*p.dgradient_dlnRho[row]*p.dgradient_dlnRho[col]/(a.P*a.chiRho))/constants::R_gas;
           least=std::min(least,.5*(H[0][0]+H[1][1]-std::hypot(H[0][0]-H[1][1],2*H[0][1])));
         }
       check(worst<1e-4,"trace metals remain a small bulk EOS contribution",worst);
       check(thermal<1e-5,"extended trace-metal join heat capacity is thermodynamic",thermal);
       check(least>0,"extended trace-metal join composition curvature stays positive",least);
       std::cout<<"trace-metal full EOS relative change "<<worst<<", thermal derivative "<<thermal<<", minimum fixed-P curvature "<<least<<'\n';
     }
     const auto helium=comp(1e-8,1e-10,.13);
     check(joined.material_jets(1.85e5,5e4,helium,10)==core.material_jets(1.85e5,5e4,helium,10),
         "dense H/He extension preserves the selected helium core",0);
     const auto hydrogen=comp(.9855,.005,5e-9);
     double derivative=0,inversion=0;
     for(double T:{1.1e5,1.5e5,2.4e5,3.1e5})for(double r:{350.,450.,550.,800.}) {
       if(T<1.2e5&&r<600)continue; // partial source weights still require the tabulated source
       const auto a=joined.material_jets(T,r,hydrogen,10);const double h=2e-5;
       for(unsigned coordinate=0;coordinate<2;++coordinate) {
         const double tp=coordinate==0?T*std::exp(h):T,tm=coordinate==0?T*std::exp(-h):T;
         const double rp=coordinate==1?r*std::exp(h):r,rm=coordinate==1?r*std::exp(-h):r;
         const auto plus=joined.material_jets(tp,rp,hydrogen,10),minus=joined.material_jets(tm,rm,hydrogen,10);
         for(unsigned k=0;k<10;++k)for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j+(k==0?0:k<4?1:2)<=2;++j) {
           const double v=a[k][i+(coordinate==0)][j+(coordinate==1)];
           derivative=std::max(derivative,std::abs((plus[k][i][j]-minus[k][i][j])/(2*h)-v)
               /(1e-2*std::abs(a[0][1][0])+std::abs(v)));
         }
       }
       for(unsigned coordinate=0;coordinate<3;++coordinate) {
         const double step=coordinate==2?2e-9:1e-5;
         auto x=std::array{hydrogen.X[0],hydrogen.X[1],hydrogen.Z()},y=x;
         x[coordinate]+=step;y[coordinate]-=step;
         const auto plus=joined.material_jets(T,r,comp(x[0],x[1],x[2]),10);
         const auto minus=joined.material_jets(T,r,comp(y[0],y[1],y[2]),10);
         constexpr unsigned second[3][3]={{4,5,6},{5,7,8},{6,8,9}};
         for(unsigned k=0;k<4;++k)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j) {
           // Resolve mixed metal derivatives by varying H/He instead: a 2e-9
           // metal perturbation loses precision in differences of large gradients.
           // The metal-metal Hessian is covered by the component EOS tests.
           if(coordinate==2&&k>0)continue;
           const double v=a[k==0?1+coordinate:second[k-1][coordinate]][i][j];
           const double error=std::abs((plus[k][i][j]-minus[k][i][j])/(2*step)-v)
               /(1e-2*std::abs(a[0][1][0])+std::abs(v));
           derivative=std::max(derivative,error);
         }
       }
       const auto s=joined.eval(T,r,hydrogen);joined.validate_composition_domain(T,r,hydrogen);
       inversion=std::max(inversion,std::abs(joined.rho_from_PT(T,s.P,hydrogen,r*1.001)/r-1));
       const auto heat=joined.composition_heat(T,r,hydrogen);
       const auto force=joined.composition_potential(T,r,hydrogen);
       check(std::isfinite(heat.exchange_enthalpy[0]+force.gradient[0]),"dense transition forces and heat",0);
     }
     check(derivative<1e-4,"dense transition thermal and mixed derivatives",derivative);
     check(inversion<1e-10,"dense transition pressure inversions",inversion);
     std::cout<<"dense transition derivative error "<<derivative<<", inversion error "<<inversion<<'\n';
     for(double r:{299.9,300.1,599.9,600.1}) {
       const auto s=joined.eval(1.5e5,r,hydrogen);
       const double rr=joined.rho_from_PT(1.5e5,s.P,hydrogen,r<600?600.2:599.8);
       check(std::abs(rr/r-1)<1e-10,"inversion across density overlap",rr/r-1);
     }
     for(auto [T,r]:{std::pair{3.1e5,800.},std::pair{1.5e5,200.}})
       check(joined.material_jets(T,r,hydrogen,10)==core.material_jets(T,r,hydrogen,10),
           "dense transition preserves zero-weight source states",0);
     // Mixed H/He liquid beyond the former Tp,H/T=2.5 cutoff. The same
     // potential must retain thermal stability and pressure inversion.
     for(auto [temperature,density]:{std::pair{108418.064,1437.6736},
                                    std::pair{90000.,1437.6736},std::pair{80000.,900.}}) {
       const auto mixture=comp(.5885613061,.232948705,1e-12);
       const auto state=joined.eval(temperature,density,mixture);
       const auto chemical=joined.composition_potential(temperature,density,mixture);
       const auto recovered=joined.rho_from_PT(temperature,state.P,mixture,density*1.001);
       check(state.cv>0 && state.chiRho>0 && std::isfinite(chemical.hessian[0][1]),
             "mixed quantum liquid thermal and chemical response",state.cv);
       check(std::abs(recovered/density-1)<1e-9,"mixed quantum liquid inversion",recovered/density-1);
     }
     // A supported pressure-ionized mixed shell must permit its Newton trial.
     // The old theta_H=3.5 admission blocked relaxation before the solution changed.
     {const auto c=comp(.49627097,.21243633,2e-24);const double T=77531.803,rho=1532.0545;
      const auto state=joined.eval(T,rho,c);
      const auto force=joined.composition_potential(T,rho,c);
      check(state.cv>0&&state.chiRho>0&&std::isfinite(force.gradient[0]),
            "mixed cold shell Newton trial is physically supported",state.cv);
      const double found=joined.rho_from_PT(T,state.P,c,rho*1.001);
      check(std::abs(found/rho-1)<1e-9,"mixed cold shell trial pressure inversion",found/rho-1);}
     for(const auto state:{std::array<double,4>{70000.,1532.,.4963,.2124},
                            std::array<double,4>{71000.,2220.,.0188,5.7e-6},
                            std::array<double,4>{67000.,1300.,.5,.2},
                            std::array<double,4>{69000.,2200.,.02,.0001}}) {
       const auto c=comp(state[2],state[3],1e-24);const auto s=joined.eval(state[0],state[1],c);
       check(s.cv>0&&s.chiRho>0,"source-assessed70kK mixed layer",s.cv);
     }
     // A dilute-H layer on the cold track passes theta_H=4 while remaining
     // a nondegenerate ion liquid. Check the admitted EOS, not only its guard.
     for(auto [T,r,X,Y3]:{std::tuple{65000.,2230.,.01553,1.418e-6},
                          std::tuple{63000.,2070.,.06366,4.888e-5}}) {
       const auto c=comp(X,Y3,1e-12);const auto s=joined.eval(T,r,c);
       const auto potential=joined.composition_potential(T,r,c);
       const double h=1e-5;
       const auto plus=joined.eval(T*std::exp(h),r,c),minus=joined.eval(T*std::exp(-h),r,c);
       const double cv_fd=(plus.E-minus.E)/(2*h*T);
       check(s.cv>0&&s.chiRho>0&&std::isfinite(potential.hessian[0][1]),
             "bounded quantum H layer remains stable",s.cv);
       check(std::abs(cv_fd/s.cv-1)<1e-5,"bounded quantum H heat derivative",cv_fd/s.cv-1);
       const double recovered=joined.rho_from_PT(T,s.P,c,r*1.001);
       check(std::abs(recovered/r-1)<1e-9,"bounded quantum H pressure inversion",recovered/r-1);
     }
     // The crystallization front can pass below the core's density join.
     // The dense transition must carry that same potential and solid mobility
     // weight, including derivatives, instead of forcing helium to be liquid.
     {const auto mixture=comp(5.85e-7,1.61e-6,1e-40);
      MixturePhaseOptions phase;phase.liquid_continuation_gamma=200.;
      double heat_error=0,phase_error=0;
      for(double temperature:{52000.,57000.,62000.})for(double density:{2200.,2900.}) {
        const auto state=joined.eval(temperature,density,mixture);
        const auto response=cold_helium_solid_response(temperature,density,mixture,options);
        const auto raw=ion_mixture_phase_weight_response(temperature,density,mixture,phase);
        check(state.cv>0&&state.chiRho>0,"phase joins retain positive material response",state.cv);
        check(std::abs(response[0]-raw[0])<1e-12,"dense transition retains full phase weight",response[0]-raw[0]);
        const double step=1e-5;
        const auto plus=joined.eval(temperature*std::exp(step),density,mixture);
        const auto minus=joined.eval(temperature*std::exp(-step),density,mixture);
        heat_error=std::max(heat_error,std::abs((plus.E-minus.E)/(2*step*temperature)/state.cv-1));
        for(unsigned coordinate=0;coordinate<2;++coordinate) {
          const auto rp=cold_helium_solid_response(temperature*std::exp(coordinate==0?step:0),
                                                 density*std::exp(coordinate==1?step:0),mixture,options);
          const auto rm=cold_helium_solid_response(temperature*std::exp(coordinate==0?-step:0),
                                                 density*std::exp(coordinate==1?-step:0),mixture,options);
          phase_error=std::max(phase_error,std::abs((rp[0]-rm[0])/(2*step)-response[1+coordinate])
                                         /(1+std::abs(response[1+coordinate])));
        }
      }
      check(heat_error<1e-5,"phase-joined thermal derivative",heat_error);
      check(phase_error<1e-5,"phase-joined mobility derivatives",phase_error);
      auto liquid=options;liquid.mixture_phase=false;
      bool refused=false;try{dense_hhe_transition_validate(57000.,2900.,mixture,liquid);}
      catch(const std::domain_error&){refused=true;}
      check(refused,"liquid-only option retains its coupling limit",0);
      refused=false;try{joined.eval(50000.,2200.,comp(.02,1e-5,1e-12));}
      catch(const std::domain_error&){refused=true;}
      check(refused,"unsupported hydrogen-rich crystal still refuses",0);
     }
     {const auto mixture=comp(.8645,.04,1e-12);
      const auto state=joined.eval(64180.,1174.,mixture);
      check(state.cv>0&&state.chiRho>0,"proton statistical extension has positive response",state.cv);
     }
     // Nearly pure H retains its separate lower-temperature domain.
     // The mixed-layer extension leaves the warm anchors unchanged.
     for(double T:{55000.,65000.,80000.,95000.}) {
       const auto near_h=comp(.9992,.00079,1e-10);
       const double r=T<9e4?600.:800.;
       const auto s=joined.eval(T,r,near_h);
       const auto force=joined.composition_potential(T,r,near_h);
       const auto heat=joined.composition_heat(T,r,near_h);
       check(s.cv>0&&s.chiRho>0&&std::isfinite(force.gradient[0]+heat.exchange_enthalpy[1]),
             "cold nearly pure-H transition thermal and composition responses",s.cv);
       const auto recovered=joined.rho_from_PT(T,s.P,near_h,r*1.001);
       check(std::abs(recovered/r-1)<1e-9,"cold nearly pure-H transition pressure inversion",recovered/r-1);
     }
     for(auto [T,r,z]:{std::tuple{4.0e4,800.,1e-10},std::tuple{1.5e5,6100.,1e-10},std::tuple{1.5e5,800.,2e-4}}) {
       bool refused=false;try{joined.eval(T,r,comp(.99,.005,z));}catch(const std::domain_error&){refused=true;}
       check(refused,"dense transition physical domain refusal",T);
     }
     for(auto [T,r]:{std::pair{3.653e5,4329.},std::pair{2.9e5,5990.},std::pair{1.5e5,4300.}}) {
       const auto mixture=comp(.00514,.0001625,5e-10);
       const auto s=joined.eval(T,r,mixture);
       const auto recovered=joined.rho_from_PT(T,s.P,mixture,r*1.001);
       check(std::abs(recovered/r-1)<1e-9 && s.cv>0 && s.chiRho>0,
             "dense overlap source and cold potential have common coverage",recovered/r-1);
     }
    }
  } else std::cout<<"join checks skipped (EMBER_COLD_HELIUM_FAMILY not set)\n";
  {ColdHeliumOptions o;o.liquid_continuation_gamma=200.;
   const auto low_z=comp(.02,1e-5,1e-12);
   bool supported=true;try{dense_hhe_transition_validate(65000.,2200.,low_z,o);}
   catch(const std::domain_error&){supported=false;}
   check(supported,"ordinary H extension admitted in assessed dilute liquid",0);
   for(auto [T,r,X,Z]:{std::tuple{65000.,2200.,.02,.02},
                       std::tuple{100000.,6000.,.002,1e-12},
                       std::tuple{60000.,2000.,.99,1e-12},
                       std::tuple{40000.,2200.,.02,1e-12}}) {
     auto domain=o;domain.max_mixture_hydrogen=1.;
     bool refused=false;try{cold_helium_validate(T,r,comp(X,1e-5,Z),domain);}
     catch(const std::domain_error&e){refused=std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}
     check(refused,"H extension retains metal, density, exchange and quantum limits",T);
   }
   o.maximum_hydrogen_quantum=2.5;bool refused=false;
   try{dense_hhe_transition_validate(65000.,2200.,low_z,o);}catch(const std::domain_error&){refused=true;}
   check(refused,"explicit tighter ordinary-H limit survives the transition",0);
  }
  // Dilute core H may reach theta_H=8; non-dilute metal-rich H retains4.
  {ColdHeliumOptions options;options.mixture_phase=true;options.deep_solid=true;
   options.liquid_continuation_gamma=200.;options.dense_transition=true;
   // Saved cold-envelope states in the overlap between the two density joins.
   // This checks the underlying transition directly, without a table fallback.
   for(auto [T,rho]:{std::pair{118918.7,2959.267},std::pair{118768.1,2889.903}}) {
     const auto mixture=comp(2.5e-4,4.5e-5,1e-30);
     bool admitted=true;
     try{dense_hhe_transition_validate(T,rho,mixture,options);}catch(const std::domain_error&){admitted=false;}
     check(admitted,"trace H retains common quantum support across density joins",rho);
     bool ordinary_refused=false,strict_refused=false;
     try{dense_hhe_transition_validate(1e5,6000.,comp(.002,4.5e-5,1e-30),options);}
     catch(const std::domain_error&){ordinary_refused=true;}
     auto strict=options;strict.maximum_trace_hydrogen_quantum=2.5;
     try{dense_hhe_transition_validate(T,rho,mixture,strict);}
     catch(const std::domain_error&){strict_refused=true;}
     check(ordinary_refused&&strict_refused,"ordinary and explicitly tighter H limits remain",rho);
   }}
  {auto rejected=[](double T,double rho,const Composition& c){try{cold_helium_validate(T,rho,c);return false;}catch(const std::domain_error&){return true;}};
   check(!rejected(3.02e5,5e4,comp(3e-8,1e-14,.13)),"trace core hydrogen at T_p,H/T 4.1 supported",0);
   check(rejected(3.02e5,5e4,comp(2e-3,1e-14,.13)),"non-dilute hydrogen keeps T_p,H/T <= 4",0);
   {bool h_limit=false;   // T_p,H/T 8.31 with Gamma_He 127: refused by the hydrogen limit, not the host limit
    try{cold_helium_validate(2.1e5,1e5,comp(3e-8,1e-14,.13));}
    catch(const std::domain_error& e){h_limit=std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}
    check(h_limit,"dilute hydrogen beyond T_p,H/T 8 refused",0);}
   check(!rejected(2.25e5,1e5,comp(5e-4,1e-14,.13)),"dilute hydrogen (X 5e-4) at T_p,H/T 7.75 supported",0);
   // Metal-rich core below the former mean-coupling limit (Gamma_MCP 103 at 2.86e5 K) with helium well inside its liquid range.
   check(!rejected(2.864e5,5.03e4,comp(1e-12,1e-14,.13)),"metal-rich helium liquid beyond mean coupling 100 supported",0);
   {bool helium_limit=false;
    try{(void)cold_helium_material_jets(1.57e5,5.03e4,comp(0,1e-14,.13),1);}
    catch(const std::domain_error& e){helium_limit=std::string(e.what()).find("helium coupling")!=std::string::npos;}
    check(helium_limit,"helium coupling above 130 refused by the host limit",0);
    check(std::isfinite(cold_helium_material_jets(1.69e5,5.03e4,comp(0,1e-14,.13),1)[0][0][0]),"helium coupling 125 supported",0);}
   const auto j=cold_helium_material_jets(3.02e5,5e4,comp(3e-8,1e-14,.13),10);
   check(std::isfinite(j[1][0][0]+j[4][0][0]),"trace-hydrogen composition channels finite",0);}
  {ColdHeliumOptions phase;phase.mixture_phase=true;phase.liquid_continuation_gamma=200;
   const auto c=comp(1e-6,1e-14,.13);const double T=1.1e5,rho=5e4,h=2e-5;
   const auto j=cold_helium_material_jets(T,rho,c,10,phase);
   const auto plus=cold_helium_material_jets(T*std::exp(h),rho,c,10,phase);
   const auto minus=cold_helium_material_jets(T*std::exp(-h),rho,c,10,phase);
   double error=0;
   for(unsigned k=0;k<10;++k)for(unsigned i=0;i+1+(k==0?0:k<4?1:2)<=3;++i) {
     const double exact=j[k][i+1][0],fd=(plus[k][i][0]-minus[k][i][0])/(2*h);
     error=std::max(error,std::abs(fd-exact)/(constants::R_gas+std::abs(exact)));
   }
   check(error<1e-5,"colder trace-H thermal and composition derivatives",error);
   check(helmholtz_response(T,rho,j[0]).state.cv>0,"colder trace-H heat capacity positive",0);
   for(auto [t,x]:{std::pair{T,1.01e-6},std::pair{1e5,1e-8}}) {
     bool refused=false;try{cold_helium_validate(t,rho,comp(x,1e-14,.13),phase);}
     catch(const std::domain_error& e){refused=std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}
     check(refused,"colder trace-H domain remains bounded",t);
   }
  }
  {ColdHeliumOptions branch;branch.phase_model_branch=true;
   branch.max_helium_gamma=250.;branch.liquid_continuation_gamma=200.;
   const double T=46000.,rho=5500.;
   for(double X:{1.9e-7,3e-6,1e-5}) {
     const auto c=comp(X,1e-7,1e-28);
     const auto material=cold_helium_material_jets(T,rho,c,10,branch);
     check(helmholtz_response(T,rho,material[0]).state.cv>0,
           "equilibrium liquid branch admits enriched trace H",X);
     auto ordinary=branch;ordinary.phase_model_branch=false;
     bool refused=false;try{cold_helium_validate(T,rho,c,ordinary);}
     catch(const std::domain_error& e){refused=std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}
     check(refused,"ordinary liquid retains its trace quantum bound",X);
   }
   bool refused=false;try{cold_helium_validate(T,rho,comp(1.01e-5,1e-7,1e-28),branch);}
   catch(const std::domain_error& e){refused=std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}
   check(refused,"phase branch retains upper trace-H fraction",0);
   auto tighter=branch;tighter.maximum_ultratrace_hydrogen_quantum=8.;
   refused=false;try{cold_helium_validate(T,rho,comp(3e-6,1e-7,1e-28),tighter);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"explicit tighter phase-branch quantum limit survives",0);
  }
  {ColdHeliumOptions off;off.mixture_phase=true;off.liquid_continuation_gamma=200;
   auto on=off;on.deep_solid=true;const auto c=comp(2e-8,1e-14,.13);const double rho=5e4,h=2e-5;
   for(double T:{1e5,7e4,4.6e4,3.5e4}) {
     bool refused=false;try{cold_helium_validate(T,rho,c,off);}catch(const std::domain_error&){refused=true;}
     check(refused,"colder crystal retains default refusal",T);
     const auto j=cold_helium_material_jets(T,rho,c,10,on);
     check(helmholtz_response(T,rho,j[0]).state.cv>0,"fitted crystal has positive heat capacity",T);
     double error=0;
     for(unsigned axis=0;axis<2;++axis) {
       const auto a=cold_helium_material_jets(T*std::exp(axis==0?h:0),rho*std::exp(axis==1?h:0),c,10,on);
       const auto b=cold_helium_material_jets(T*std::exp(axis==0?-h:0),rho*std::exp(axis==1?-h:0),c,10,on);
       for(unsigned k=0;k<10;++k)for(unsigned i=0;i<3;++i)for(unsigned d=0;i+d+(k==0?0:k<4?1:2)<3;++d) {
         const double exact=j[k][i+(axis==0)][d+(axis==1)],fd=(a[k][i][d]-b[k][i][d])/(2*h);
         error=std::max(error,std::abs(fd-exact)/(constants::R_gas+std::abs(exact)));
       }
     }
     check(error<2e-5,"fitted-solid thermal density and composition derivatives",error);
   }
   for(auto [T,x]:{std::pair{2.5e4,2e-8},std::pair{1e5,2e-3}}) {
     bool refused=false;try{cold_helium_validate(T,rho,comp(x,1e-14,.13),on);}catch(const std::domain_error&){refused=true;}
     check(refused,"fitted solid retains He quantum and hydrogen fraction limits",T);
   }
   for(double T:{2e5,5e5,8e5})
     check(cold_helium_material_jets(T,rho,c,10,on)==cold_helium_material_jets(T,rho,c,10,off),
           "solid extension preserves supported states",T);
   const auto near=comp(1.03e-6,7.7e-10,.0006885);
   MixturePhaseOptions p;p.liquid_continuation_gamma=200;
   for(double margin:{15.,17.}) {
     double lo=5e4,hi=2e5;
     for(int k=0;k<50;++k){const double T=.5*(lo+hi);if(ion_mixture_phase_weight(T,3e4,near,p)[1]<-margin)lo=T;else hi=T;}
     bool supported=true;try{cold_helium_validate(.5*(lo+hi),3e4,near,on);}catch(const std::domain_error&){supported=false;}
     check(supported==(margin>16),"solid extension requires negligible liquid contribution",margin);
   }
  }
  {
   // The trace-He3 option must reach both the base and the phase correction.
   // He3 has Tp/T=31 here, while the dominant He4 remains below 30.
   const double rho=5e4;const auto c=comp(2e-8,1e-14,.13);
   const double lnne=std::log(rho*c.mu_elec_inv()/constants::amu);
   const double T=4e4*detail::ioffe::plasma(std::log(4e4),lnne,3.,2.).tpt/31.;
   ColdHeliumOptions off;off.mixture_phase=true;off.deep_solid=true;
   off.liquid_continuation_gamma=200;
   auto on=off;on.trace_quantum_extension=true;
   bool refused=false;
   try{cold_helium_material_jets(T,rho,c,1,off);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"trace He3 still refused without its option",T);
   bool supported=true;
   try {
     const auto jets=cold_helium_material_jets(T,rho,c,10,on);
     supported=helmholtz_response(T,rho,jets[0]).state.cv>0;
     supported=supported&&cold_helium_solid_response(T,rho,c,on)[0]>.999;
   }catch(const std::domain_error&){supported=false;}
   check(supported,"trace He3 option reaches the occupied crystal",T);
   check(cold_helium_material_jets(4e4,rho,c,10,on)==
         cold_helium_material_jets(4e4,rho,c,10,off),
         "trace He3 routing preserves already-supported crystal",0);
   refused=false;
   try{cold_helium_material_jets(T,rho,comp(2e-8,1e-4,.13),1,on);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"non-trace He3 retains the original limit",T);
  }
  {
   const double rho=50889.;const auto c=comp(2e-8,1e-14,.1398);
   const double lnne=std::log(rho*c.mu_elec_inv()/constants::amu);
   const double Tp=4e4*detail::ioffe::plasma(std::log(4e4),lnne,4.,2.).tpt;
   ColdHeliumOptions o;o.mixture_phase=true;o.deep_solid=true;
   o.liquid_continuation_gamma=200;o.trace_quantum_extension=true;
   o.crystal_quantum_extension=true;
   for(double theta:{35.,50.,60.}) {
     const double T=Tp/theta,h=1e-4;
     const auto j=cold_helium_material_jets(T,rho,c,10,o);
     const auto state=helmholtz_response(T,rho,j[0]).state;
     check(state.cv>0&&state.P>0,"metal-enriched quantum crystal is thermally stable",theta);
     check(cold_helium_solid_response(T,rho,c,o)[0]>.999999,
           "metal-enriched core occupies crystal",theta);
     auto energy=[&](double t){return helmholtz_response(t,rho,
         cold_helium_material_jets(t,rho,c,1,o)[0]).state.E;};
     const double cv=(energy(T*std::exp(h))-energy(T*std::exp(-h)))/(2*h*T);
     check(std::abs(cv/state.cv-1)<1e-4,"quantum crystal heat capacity matches energy derivative",cv/state.cv-1);
   }
  }
  {
   // The same conditional proton model applies on both sides of the trace threshold.
   ColdHeliumOptions o;o.phase_model_branch=true;o.max_helium_gamma=250;
   o.liquid_continuation_gamma=200;o.bc22_proton_extension=true;
   for(double X:{1.1e-4,2.2e-4,9.9e-4,1.001e-3,.002}) {
     const auto c=comp(X,1e-8,1e-28);bool supported=true;
     try {
       const auto j=cold_helium_material_jets(33000.,2303.,c,10,o);
       const auto state=helmholtz_response(33000.,2303.,j[0]).state;
       supported=state.cv>0&&state.chiRho>0;
     }catch(const std::domain_error&){supported=false;}
     check(supported,"conditional proton domain covers smaller H fractions",X);
   }
   const auto c=comp(2.2e-4,1e-8,1e-28);
   auto off=o;off.bc22_proton_extension=false;
   bool refused=false;try{cold_helium_validate(33000.,2303.,c,off);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"trace-H theta8 default is retained",0);
   auto strict=o;strict.maximum_trace_hydrogen_quantum=2.5;
   refused=false;try{cold_helium_validate(33000.,2303.,c,strict);}
   catch(const std::domain_error&){refused=true;}
   check(refused,"explicit tighter trace-H bound is retained",0);
   for(auto [T,r,z]:{std::tuple{33000.,2303.,2e-4},std::tuple{48000.,6000.,1e-28}}) {
     refused=false;try{cold_helium_validate(T,r,comp(2.2e-4,1e-8,z),o);}
     catch(const std::domain_error&e){refused=std::string(e.what()).find("hydrogen quantum")!=std::string::npos;}
     check(refused,"trace extension keeps metal and proton-density restrictions",T);
   }
  }
  { // Reconstructing a fixed candidate Z from species must not make a domain hole.
   ColdHeliumOptions o;o.phase_model_branch=true;o.max_helium_gamma=1200;
   o.bc22_proton_extension=true;o.proton_exchange_extension=true;
   o.hydrogen_freezing=HydrogenFreezing::screened_rs200;
   for(double z:{1e-4,std::nextafter(1e-4,1.),1e-4*(1+4*std::numeric_limits<double>::epsilon())}) {
     bool ok=true;try{cold_helium_validate(8340.,2207.,comp(.1634,.001,z),o);}
     catch(const std::domain_error&){ok=false;}
     check(ok,"trace phase metal limit permits species-sum roundoff",z);
     bool anchor=true;try{(void)ion_quantum_liquid_jets(2e5,2207.,comp(.1634,.001,z),1);}
     catch(const std::domain_error&){anchor=false;}
     check(anchor,"trace phase warm anchor uses the same metal bound",z);
   }
   bool rejected=false;
   try{cold_helium_validate(8340.,2207.,comp(.1634,.001,2e-4),o);}
   catch(const std::domain_error&){rejected=true;}
   check(rejected,"trace phase metal domain remains physically bounded",0);
  }
  std::cout<<"cold helium base: failures "<<failures<<'\n';
  return failures?1:0;
}

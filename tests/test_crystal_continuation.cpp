// Deep-solid crystal continuation (optional): scope, admission, refusal and unchanged warm behaviour.
#include "ember/ion_phase.hpp"
#include "ember/cold_helium_base.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/composition.hpp"
#include "ember/constants.hpp"
#include <cmath>
#include <cstdio>
#include <functional>
#include <stdexcept>
using namespace ember;
static int failures=0;
static void check(bool ok,const char* what){std::printf("%s %s\n",ok?"PASS":"FAIL",what);if(!ok)++failures;}
static Composition comp(double X,double Y3,double Z){auto c=solar_scaled(X,Z);c.basis=AbundanceBasis::baryon_mass;
  c.metal_inventory=MetalInventory::gs98;c.X[0]=X;c.X[1]=Y3;double s=0;for(std::size_t k=0;k<NSPEC;++k)if(k!=2)s+=c.X[k];c.X[2]=1-s;return c;}
static double theta_he(double T,double rho,const Composition& c,double A){
  const double Ye=c.X[0]+(2./3)*c.X[1]+.5*c.X[2]+c.group_ion_moment(1)*c.Z();
  return detail::ioffe::plasma(std::log(T),std::log(rho*Ye/constants::amu),A,2.).tpt;}
static double T_at_theta(double theta,double rho,const Composition& c){
  const double A=c.X[1]>0?3.:4.;const double T0=1e4;return T0*theta_he(T0,rho,c,A)/theta;}   // theta ~ 1/T at fixed n_e
static bool throws(const std::function<void()>& f){try{f();return false;}catch(const std::domain_error&){return true;}}
int main(){
  MixturePhaseOptions off;off.liquid_continuation_gamma=200;off.crystal_quantum_extension=true;off.trace_quantum_extension=true;
  off.trace_hydrogen=1e-4;
  auto on=off;on.crystal_continuation=true;
  const double rho=5e4;const auto he=comp(1e-9,0,.1);
  // 1. Warm overlap (theta 50 < 60): continuation on reproduces the existing smooth minimum exactly.
  {const double T=T_at_theta(50,rho,he);
   const auto a=ion_mixture_phase_difference_jets(T,rho,he,10,off),b=ion_mixture_phase_difference_jets(T,rho,he,10,on);
   bool same=true;for(int k=0;k<10;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)same&=a[k][i][j]==b[k][i][j];
   check(same,"warm overlap (theta 50): phase jets identical with and without continuation");
   check(ion_mixture_phase_weight(T,rho,he,off)[0]==ion_mixture_phase_weight(T,rho,he,on)[0],"warm overlap: solid weight identical");}
  // 2. Deep crystal (theta 1000): refused without the option, admitted with it; crystal capacity positive with a Debye limit.
  {const double T=T_at_theta(1000,rho,he);
   check(throws([&]{(void)ion_mixture_phase_difference_jets(T,rho,he,10,off);}),"deep crystal (theta 1000) refused without continuation");
   bool admitted=!throws([&]{(void)ion_mixture_phase_difference_jets(T,rho,he,10,on);});
   check(admitted,"deep crystal (theta 1000) admitted with continuation");
   if(admitted){const auto w=ion_mixture_phase_weight(T,rho,he,on);check(w[0]==1&&w[1]<-16,"deep crystal: solid weight 1 (crystal limit)");}
   const double Ye=he.X[0]+.5*he.X[2]+he.group_ion_moment(1)*he.Z(),ln=std::log(rho*Ye/constants::amu);
   const auto j=ion_ocp_solid_jet(std::log(T),ln,4,2,IonScreening::fitted_screening);
   const double cv=-(j[1][0]+j[2][0]),slope=(j[2][0]+j[3][0])/(j[1][0]+j[2][0]);
   check(cv>0,"deep crystal: positive ionic heat capacity");
   check(std::abs(slope-3)<.01,"deep crystal: Debye limit dln cv/dln T = 3");
   ColdHeliumOptions co;co.mixture_phase=true;co.deep_solid=true;co.liquid_continuation_gamma=200;co.crystal_quantum_extension=true;
   co.trace_quantum_extension=true;co.reduced_hydrogen_anharmonic=true;co.crystal_continuation=true;
   check(!throws([&]{cold_helium_validate(T,rho,he,co);}),"deep crystal: cold-He domain admits the continued state");
   co.crystal_continuation=false;
   check(throws([&]{cold_helium_validate(T,rho,he,co);}),"deep crystal: cold-He domain refuses it without the option");}
  // 3. Invalid states stay refused with the option on.
  check(throws([&]{(void)ion_mixture_phase_difference_jets(T_at_theta(2e4,rho,he),rho,he,10,on);}),"theta beyond 1e4 refused");
  {const double rhoh=5e9;   // r_s,i below 500
   check(throws([&]{(void)ion_mixture_phase_difference_jets(T_at_theta(1000,rhoh,he),rhoh,he,10,on);}),"r_s,i below the fitted range refused");}
  // 4. Non-solid anchor refused (anchor dominance requirement made unattainable).
  {auto strict=on;strict.continuation_margin=1e9;
   check(throws([&]{(void)ion_mixture_phase_difference_jets(T_at_theta(1000,rho,he),rho,he,10,strict);}),"anchor not solid-dominated: refused");}
  // 5. Hydrogen-rich/interface negative control: identical behaviour with and without the option above theta 60.
  {const auto h=comp(.3,0,1e-8);const double rhoi=3e3;
   for(double th:{40.,70.,120.}){const double T=T_at_theta(th,rhoi,h);
     bool ta=false,tb=false;std::array<HelmholtzJet,10> a{},b{};
     try{a=ion_mixture_phase_difference_jets(T,rhoi,h,10,off);}catch(const std::domain_error&){ta=true;}
     try{b=ion_mixture_phase_difference_jets(T,rhoi,h,10,on);}catch(const std::domain_error&){tb=true;}
     bool same=ta==tb;if(same&&!ta)for(int k=0;k<10;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)same&=a[k][i][j]==b[k][i][j];
     char m[120];std::snprintf(m,sizeof m,"H-rich control (X 0.3, theta %.0f): unchanged by the option (%s)",th,ta?"refused both":"same jets");
     check(same,m);}}
  // 6. Admitted controls must stay admitted and identical: warm H-rich liquid, and near-trace He-rich material just above
  //    the trace-hydrogen limit (outside the continuation scope).
  {struct Case{Composition c;double rho,T;const char* name;};
   const Case cases[]{{comp(.3,0,1e-8),3e3,1e5,"H-rich liquid (X 0.3, rho 3e3, T 1e5)"},{comp(2e-4,0,.1),3e3,1e5,"near-trace H (X 2e-4, rho 3e3, T 1e5)"},
                      {comp(5e-5,0,.1),5e4,1e5,"trace-H He solid (X 5e-5, rho 5e4, T 1e5)"},
                      {comp(1e-9,1e-8,.1),5e4,T_at_theta(55,5e4,comp(1e-9,1e-8,.1)),"He-rich with He3, theta_He3 55"}};
   for(const auto& k:cases){const double T=k.T;bool ta=false,tb=false;std::array<HelmholtzJet,10> a{},b{};
     try{a=ion_mixture_phase_difference_jets(T,k.rho,k.c,10,off);}catch(const std::domain_error&){ta=true;}
     try{b=ion_mixture_phase_difference_jets(T,k.rho,k.c,10,on);}catch(const std::domain_error&){tb=true;}
     bool same=!ta&&!tb;if(same)for(int q=0;q<10;++q)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)same&=a[q][i][j]==b[q][i][j];
     char m[140];std::snprintf(m,sizeof m,"admitted control unchanged: %s (off %s, on %s)",k.name,ta?"refused":"admitted",tb?"refused":"admitted");check(same,m);}}
  std::printf("%d failures\n",failures);return failures?1:0;
}

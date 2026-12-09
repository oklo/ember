#include "ember/proton_screening.hpp"
#include "ember/ion_phase.hpp"
#include "ember/ion_quantum.hpp"
#include "ember/hhe_phase.hpp"
#include "ember/constants.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* message){if(!ok){++failures;std::cerr<<message<<'\n';}}
struct ProtonState {
 double a,ln;
 explicit ProtonState(double rs) {
  constexpr double e=4.80320471257e-10;
  const double hb=constants::h/(2*std::numbers::pi);
  a=rs*hb*hb/(constants::amu*e*e);ln=std::log(3/(4*std::numbers::pi*a*a*a));
 }
 double logT(double gamma)const {constexpr double e=4.80320471257e-10;return std::log(e*e/(a*constants::kB*gamma));}
 double difference(double gamma,bool matched)const {
  const double lt=logT(gamma);
  using J=detail::Taylor3<2>;
  const auto p=detail::ioffe::plasma(J(lt),J(ln),1.,1.);
  const double fl=(detail::ioffe::ideal_ion(p)+detail::ioffe::fition9_continued(p.gami,200.)).value()
      +detail::bc22_liquid_quantum_per_mass(lt,ln,1.,1.)[0][0]/constants::R_gas;
  double fs=ion_ocp_solid_jet(lt,ln,1.,1.,IonScreening::ocp,true,HydrogenFreezing::screened_rs200)[0][0]/constants::R_gas;
  if(matched)fs+=proton_crystal_screening_delta(lt,ln)[0][0]/constants::R_gas;
  return fs-fl;
 }
 double melting(bool matched)const {
  double lo=150,hi=320;
  check(difference(lo,matched)>0&&difference(hi,matched)<0,"melting root bracket");
  for(int i=0;i<40;++i){double m=(lo+hi)/2;if(difference(m,matched)>0)lo=m;else hi=m;}
  return (lo+hi)/2;
 }
};
}
int main()try {
 double worst_melting=0,worst_derivative=0,worst_cv=0;
 for(double rs:{200.,240.,300.,500.,1000.,2000.,3000.}) {
  ProtonState p(rs);
  worst_melting=std::max(worst_melting,std::abs(p.melting(true)/p.melting(false)-1));
  const double lt=p.logT(300),h=rs==200.?1e-7:1e-4;
  const auto j=proton_crystal_screening_delta(lt,p.ln);
  const auto screened=ion_ocp_solid_jet(lt,p.ln,1.,1.,IonScreening::fitted_screening,true,HydrogenFreezing::screened_rs200);
  const auto bare=ion_ocp_solid_jet(lt,p.ln,1.,1.,IonScreening::ocp,true,HydrogenFreezing::screened_rs200);
  using J=detail::Taylor3<2>;
  const auto point=detail::ioffe::plasma(J::variable(lt,0),J::variable(p.ln,1),1.,1.);
  const auto liquid=constants::R_gas*detail::ioffe::fscr_liquid(point);
  // A temperature-independent energy alignment must not alter the fitted solid Cv.
  const double cv=-(bare[1][0]+bare[2][0]+liquid.derivative({1,0})+liquid.derivative({2,0})+j[1][0]+j[2][0]);
  const double expected=-(screened[1][0]+screened[2][0]);
  worst_cv=std::max(worst_cv,std::abs(cv-expected)/constants::R_gas);
  check(cv>0,"positive proton-crystal heat capacity");
  for(unsigned d=0;d<2;++d) {
   const auto a=proton_crystal_screening_delta(lt+(d==0?h:0),p.ln+(d==1?h:0));
   const auto b=proton_crystal_screening_delta(lt-(d==0?h:0),p.ln-(d==1?h:0));
   for(unsigned i=0;i<3;++i)for(unsigned k=0;i+k<3;++k) {
    const double exact=j[i+(d==0)][k+(d==1)],fd=(a[i][k]-b[i][k])/(2*h);
    const double error=std::abs(fd-exact)/(constants::R_gas+std::abs(exact));
    if(error>2e-4)std::cerr<<"derivative rs "<<rs<<" d "<<d<<" orders "<<i<<k<<" error "<<error<<'\n';
    worst_derivative=std::max(worst_derivative,error);
   }
  }
 }
 check(worst_melting<5e-4,"conditional melting curve retained to 0.05 percent");
 check(worst_derivative<2e-4,"screening derivative consistency through third order");
 check(worst_cv<1e-9,"energy alignment has no heat capacity");
 for(double rs:{179.,4001.}){
  ProtonState p(rs);const auto j=proton_crystal_screening_delta(p.logT(250),p.ln);
  for(const auto&row:j)for(double x:row)check(x==0,"screening correction vanishes outside stated density range");
 }
 HHePhaseOptions o;o.hydrogen_freezing=HydrogenFreezing::screened_rs200;
 o.proton_polarization=ProtonPolarization::melting_matched;
 o.mixed_hydrogen_extension=true;o.bc22_proton_extension=true;o.proton_exchange_extension=true;
 o.cold_trace_hydrogen=true;o.dilute_hydrogen_band=true;o.trace_quantum_extension=true;
 o.crystal_quantum_extension=true;o.ultratrace_hydrogen=1e-4;o.maximum_liquid_gamma=1200;
 const PhaseCoordinates q{std::log(11000.),std::log(1100.),.7,.001,1e-10};
 const auto l=hhe_phase_potential(q,HHePhase::liquid,o),s=hhe_phase_potential(q,HHePhase::solid,o),d=hhe_phase_difference(q,o);
 auto old=o;old.proton_polarization=ProtonPolarization::shared_liquid;
 check(l.value==hhe_phase_potential(q,HHePhase::liquid,old).value,"liquid unchanged");
 const auto agrees=[](double a,double b,double c){return std::abs(a-b-c)<1e-8*std::max({1.,std::abs(a),std::abs(b)});};
 check(agrees(s.value,l.value,d.value),"same screening reference in full potentials and difference");
 for(unsigned i=0;i<5;++i)for(unsigned j=0;j<5;++j)
  check(agrees(s.hessian[i][j],l.hessian[i][j],d.hessian[i][j]),"phase Hessian references agree");
 bool refused=false;o.hydrogen_freezing=HydrogenFreezing::off;
 try{hhe_phase_difference(q,o);}catch(const std::invalid_argument&){refused=true;}
 check(refused,"unselected melting calibration refused");
 std::cout<<"melting "<<worst_melting<<" derivatives "<<worst_derivative<<" Cv "<<worst_cv<<" failures "<<failures<<'\n';
 return failures?1:0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}

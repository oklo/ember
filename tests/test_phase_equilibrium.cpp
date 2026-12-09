#include "ember/phase_equilibrium.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ember;
namespace {
constexpr double a=.1,b=.7,kappa=4,d=.2,c=1.5;
const double t0=std::log(1e5);
PhasePotential branch(const PhaseCoordinates&q,bool second){
  const double t=q[0],r=q[1],x=q[2],y=q[3],z=q[4],center=second?b:a;
  PhasePotential p;
  p.value=r-c*t+x*(std::log(x)-1)+(y/3)*(std::log(y/3)-1)+kappa*.5*(z-center)*(z-center);
  p.gradient={-c,1,std::log(x),std::log(y/3)/3,kappa*(z-center)};
  p.hessian[2][2]=1/x;p.hessian[3][3]=1/(3*y);p.hessian[4][4]=kappa;
  if(second){p.value+=d*(t-t0);p.gradient[0]+=d;}
  return p;
}
double error(double x,double y){return std::abs(x-y)/std::max(1.,std::abs(y));}
}
int main(){
  double worst=0;unsigned failures=0;
  const PhaseEvaluator first=[](const PhaseCoordinates&q){return branch(q,false);};
  const PhaseEvaluator second=[](const PhaseCoordinates&q){return branch(q,true);};
  for(double dt:{-.2,0.,.2})for(double z:{.2,.4,.6}){
    const PhaseCoordinates q{t0+dt,std::log(1e4),1e-7,1e-9,z};
    const PhaseSplit seed{q[1]+.01,q[1]-.01,{q[2],q[3],a},{q[2],q[3],b},(z-a)/(b-a)};
    const auto result=equilibrate_phases(q,seed,first,second);
    const auto&p=result.potential;const double mu=d*dt/(b-a),slope=d/(b-a);
    // Exact common tangent of two equal-curvature composition wells.
    PhasePotential exact;
    exact.value=q[1]-c*q[0]+q[2]*(std::log(q[2])-1)+(q[3]/3)*(std::log(q[3]/3)-1)
      +mu*(z-a)-mu*mu/(2*kappa);
    exact.gradient={-c+slope*(z-a)-mu*slope/kappa,1,std::log(q[2]),std::log(q[3]/3)/3,mu};
    exact.hessian[0][0]=-slope*slope/kappa;exact.hessian[2][2]=1/q[2];exact.hessian[3][3]=1/(3*q[3]);
    exact.hessian[0][4]=exact.hessian[4][0]=slope;
    worst=std::max(worst,error(p.value,exact.value));
    for(std::size_t i=0;i<5;++i){
      worst=std::max(worst,error(p.gradient[i],exact.gradient[i]));
      for(std::size_t j=0;j<5;++j)worst=std::max(worst,error(p.hessian[i][j],exact.hessian[i][j]));
    }
    const auto&s=result.split;const double w=s.second_mass_fraction;
    if(std::abs((1-w)*std::exp(q[1]-s.log_density_first)+w*std::exp(q[1]-s.log_density_second)-1)>1e-8)++failures;
    for(std::size_t i=0;i<3;++i)
      if(std::abs(((1-w)*s.composition_first[i]+w*s.composition_second[i])/q[i+2]-1)>1e-8)++failures;
    if(error(s.composition_first[2],a+mu/kappa)>1e-8||error(s.composition_second[2],b+mu/kappa)>1e-8)++failures;
    auto invalid=q;invalid[2]=0;
    try{equilibrate_phases(invalid,seed,first,second);++failures;}catch(const std::domain_error&){}
    const PhaseEvaluator bad=[](const PhaseCoordinates&x){auto p=branch(x,false);
      p.hessian[2][2]=std::numeric_limits<double>::quiet_NaN();return p;};
    try{equilibrate_phases(q,seed,bad,second);++failures;}catch(const std::domain_error&){}
  }
  for(double dt:{-.2,0.,.2})for(double z:{.08,.1,.2}) {
    const PhaseCoordinates q{t0+dt,std::log(1e4),1e-7,1e-9,z};
    const PhaseState seed{q[1]+.01,{q[2]*.9,q[3]*1.1,b},0};
    const auto tangent=phase_tangent(q,first(q),seed,second);
    const double mu=kappa*(z-a);
    if(error(tangent.candidate.log_density,q[1])>1e-8 ||
       error(tangent.candidate.composition[2],b+z-a)>1e-8 ||
       error(tangent.excess,d*dt-mu*(b-a))>1e-8 || tangent.residual>2e-9)++failures;
    const auto same=phase_tangent(q,first(q),{q[1],{q[2],q[3],z},0},first);
    if(std::abs(same.excess)>1e-10)++failures;
    for(double fixed:{1e-20,1e-6,.3,.6}) {
      const auto constrained=phase_tangent_fixed_metals(q,first(q),seed,second,fixed);
      const double exact=d*dt+.5*kappa*((fixed-b)*(fixed-b)-(z-a)*(z-a))-mu*(fixed-z);
      if(error(constrained.excess,exact)>1e-8 || constrained.residual>2e-9
         || constrained.fixed_metal_fraction!=fixed
         || constrained.candidate.composition[2]!=fixed
         || std::abs(constrained.candidate.composition[0]/q[2]-1)>1e-8
         || std::abs(constrained.candidate.composition[1]/q[3]-1)>1e-8
         || error(constrained.candidate.log_density,q[1])>1e-8)++failures;
    }
    if(tangent.fixed_metal_fraction || same.fixed_metal_fraction)++failures;
    for(double bad:{0.,-1.,1.,std::numeric_limits<double>::quiet_NaN()}) {
      try{phase_tangent_fixed_metals(q,first(q),seed,second,bad);++failures;}
      catch(const std::invalid_argument&){}
    }
    bool refused=false;
    const PhaseEvaluator limited=[&](const PhaseCoordinates& v) {
      if(v[4]>.2)throw std::domain_error("test material coverage");return branch(v,true);
    };
    try{phase_tangent_fixed_metals(q,first(q),seed,limited,.3);}
    catch(const std::domain_error&){refused=true;}
    if(!refused)++failures;
  }
  {
    const PhaseCoordinates q{t0,std::log(1e4),1e-7,1e-9,a};
    const PhaseEvaluator saddle=[](const PhaseCoordinates&v){auto p=branch(v,true);
      p.value-=kappa*(v[4]-b)*(v[4]-b);p.gradient[4]*=-1;p.hessian[4][4]*=-1;return p;};
    try{phase_tangent(q,first(q),{q[1],{q[2],q[3],b},0},saddle);++failures;}
    catch(const std::domain_error&){}
  }
  // A dilute ideal component has a divergent raw dmu/dZ, but a finite
  // dmu/dlnZ. A linear phase offset gives an analytically known partition.
  constexpr double trace_a=.058275355397571567;
  for(double bulk_metal:{1e-40,1e-315})for(double log_target:{-270*std::log(10.),-300*std::log(10.),
                         -310*std::log(10.),-318*std::log(10.),-800.,-1000.,-1400.,-20.}) {
    const PhaseCoordinates q{10,8,.03,1e-7,bulk_metal};
    const double shift=trace_a*(std::log(q[4])-log_target);
    const auto ideal=[&](const PhaseCoordinates& v,double offset) {
      PhasePotential p;
      p.value=v[1]-3*v[0]+v[2]*(std::log(v[2])-1)
          +v[3]*(std::log(v[3])-1)+trace_a*v[4]*(std::log(v[4])-1)+offset*v[4];
      p.gradient={-3,1,std::log(v[2]),std::log(v[3]),trace_a*std::log(v[4])+offset};
      p.hessian[2][2]=1/v[2];p.hessian[3][3]=1/v[3];p.hessian[4][4]=trace_a/v[4];
      return p;
    };
    const PhaseEvaluator other=[&](const PhaseCoordinates& v){return ideal(v,shift);};
    // Both strong depletion and enrichment must converge from a distant
    // trace seed, without increasing the iteration or residual tolerances.
    const PhaseState seed{8,{.029,1.01e-7,log_target==-20.?1e-280:
        std::max(std::exp(log_target)*10,1e-280)},0};
    const auto host=ideal(q,0);
    try {
      const auto t=phase_tangent(q,host,seed,other,trace_a);
      if(std::abs(t.log_metal_fraction-log_target)>1e-8 || t.residual>2e-9)++failures;
      const double target=std::exp(log_target);
      if(target>0 ? std::abs(t.candidate.composition[2]/target-1)>1e-5
                  : t.candidate.composition[2]!=0)++failures;
      // Save and reuse ln Z even after its abundance has underflowed.
      const auto again=phase_tangent(q,host,t.candidate,other,trace_a,t.log_metal_fraction);
      if(again.iterations!=0 || std::abs(again.excess-t.excess)>1e-12)++failures;
      // Gibbs tangent excess is a(Zbulk-Zcandidate) for this ideal model.
      if(std::abs(t.excess-trace_a*(q[4]-target))>1e-10)++failures;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';++failures;}
    if(log_target==-310*std::log(10.)) {
      bool refused=false;
      try{phase_tangent(q,host,seed,other);}catch(const std::exception&){refused=true;}
      if(!refused)++failures; // no unannounced ideal assumption
    }
    try{phase_tangent(q,host,seed,other,-trace_a);++failures;}
    catch(const std::invalid_argument&){}
  }
  if(worst>1e-8)++failures;
  std::cout<<"phase equilibrium: analytic potential/response error "<<worst<<", failures "<<failures<<'\n';
  return failures?1:0;
}

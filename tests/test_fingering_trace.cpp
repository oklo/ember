#include "ember/fingering_transport.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ember;
struct UnusedEos:MaterialEos {
  std::array<HelmholtzJet,10> material_jets(double,double,const Composition&,std::size_t)const override {
    throw std::runtime_error("material queried");
  }
  void validate_composition_domain(double,double,const Composition&)const override {}
  const char* name()const override{return "unused material";}
};
struct UnusedOpacity:Opacity {
  OpacityState eval(double,double,const Composition&)const override{throw std::runtime_error("opacity queried");}
  const char* name()const override{return "unused opacity";}
};
struct Native:MetalMicroscopicTransport {
  MetalMicroscopicFaceResponse metal_eval(std::size_t,double,double,const Point&,const Composition&,
      const Point&,const Composition&,bool)const override {
    MetalMicroscopicFaceResponse r;r.carried_luminosity=7;r.conductivity=11;
    r.species.rate={2,3,5};r.species.dleft[1][2]=13;r.species.dright[2][0]=17;return r;
  }
  MicroscopicHeatResponse heat_with_total_metal_rate(std::size_t,double,double,const Point&,const Composition&,
      const Point&,const Composition&,const MetalSpeciesVector& rates,bool)const override {
    MicroscopicHeatResponse r;r.carried_luminosity=7+rates[0]*19;r.conductivity=11;
    r.total_rate_enthalpy={19,23};r.total_metal_rate_enthalpy=29;return r;
  }
  const char* name()const override{return "native test flux";}
};
int main(int argc,char**argv)try {
  const char* path=argc>1?argv[1]:std::getenv("EMBER_COLLISION_TABLE");
  if(!path)return 77;
  UnusedEos eos;UnusedOpacity opacity;Native base;ScreenedCollisionTransport collisions(path);
  BrownFingeringTransport mixing(eos,opacity,base,collisions);
  Composition a=solar_scaled(1,0),b=a;
  a.X[1]=4e-14;a.X[2]=2e-15;a.X[0]=1-a.X[1]-a.X[2];
  b.X[1]=8e-14;b.X[2]=4e-15;b.X[0]=1-b.X[1]-b.X[2];
  const auto saved_a=a,saved_b=b;Point lo{1,2,3,4},hi{2,3,4,5};
  bool asked=false;
  try{(void)mixing.face(0,1,2,lo,a,hi,b);}catch(const std::runtime_error&){asked=true;}
  if(!asked)throw std::runtime_error("default behavior changed");
  mixing.select_trace_abundance_limit(1e-12);
  const auto f=mixing.face(0,1,2,lo,a,hi,b);
  if(f.mass_conductance!=0 || f.heat_luminosity!=0)throw std::runtime_error("trace mixing not omitted");
  MetalCNFaceResponse flux;flux.rate[1]=31;flux.dleft[2][3]=37;auto before=flux;
  mixing.add_mixing_flux(flux,0,1,2,lo,a,hi,b,true);
  if(flux.rate!=before.rate || flux.dleft!=before.dleft || flux.dright!=before.dright)
    throw std::runtime_error("native CN flux changed");
  const auto native=base.metal_eval(0,1,2,lo,a,hi,b,true);
  const auto total=mixing.metal_eval(0,1,2,lo,a,hi,b,true);
  if(total.species.rate!=native.species.rate || total.species.dleft!=native.species.dleft
      || total.species.dright!=native.species.dright || total.carried_luminosity!=7 || total.conductivity!=11)
    throw std::runtime_error("microscopic response changed");
  const auto heat=mixing.heat_with_total_metal_rate(0,1,2,lo,a,hi,b,{2,3,5},true);
  if(heat.carried_luminosity!=45 || heat.conductivity!=11 || heat.total_metal_rate_enthalpy!=29)
    throw std::runtime_error("total species heat changed");
  if(a!=saved_a || b!=saved_b)throw std::runtime_error("stored composition changed");
  b.X[1]=1e-9;b.X[0]=1-b.X[1]-b.X[2];asked=false;
  try{(void)mixing.face(0,1,2,lo,a,hi,b);}catch(const std::runtime_error&){asked=true;}
  if(!asked)throw std::runtime_error("nontrace mixing was suppressed");
  for(double x:{-1.,1e-7,std::numeric_limits<double>::quiet_NaN()}) {
    bool bad=false;try{mixing.select_trace_abundance_limit(x);}catch(const std::invalid_argument&){bad=true;}
    if(!bad)throw std::runtime_error("invalid limit accepted");
  }
  std::cout<<"Trace closure preserves inventories, microscopic fluxes, heat and nontrace evaluation.\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

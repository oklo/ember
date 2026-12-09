#include "ember/eos_variable_metal.hpp"
#include "ember/fingering_transport.hpp"
#include "ember/convection.hpp"
#include <cstdlib>
#include <iostream>
#include <stdexcept>
using namespace ember;
struct UnusedRadiation final:Opacity {
 OpacityState eval(double,double,const Composition&)const override{throw std::runtime_error("stable face evaluated unsupported radiative transport");}
 const char* name()const override{return "unused radiation";}
};
struct ConstantRadiation final:Opacity {
 OpacityState eval(double,double,const Composition&)const override{return {1e4,0,0};}
 const char* name()const override{return "constant test opacity";}
};
Composition material(double X,double Y3,double Y4){auto c=solar_scaled(X,0);c.X[1]=Y3;c.X[2]=Y4;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;return c;}
int main(int argc,char**argv)try{
 const char* family=argc>1?argv[1]:std::getenv("EMBER_COLD_HELIUM_FAMILY");
 const char* collisions=argc>2?argv[2]:std::getenv("EMBER_COLLISION_TABLE");
 if(!family||!collisions){std::cout<<"requires an EOS family and collision table\n";return 77;}
 ColdHeliumOptions o;o.mixture_phase=true;o.liquid_continuation_gamma=200;o.dense_transition=true;
 VariableMetalHelmholtzEos eos(family,HelmholtzTableEos::Mixture::allow_documented_proxy,
  VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,o,VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
 ScreenedCollisionTransport col(collisions);ScreenedMetalMicroscopicTransport base(eos,col,true,5e4);
 UnusedRadiation radiation;BrownFingeringTransport transport(eos,radiation,base,col,OscillatoryMixing::growth_squared);
 // Near-pure-H faces. Separate density inversions can reverse a stable
 // contrast; rounding dominant H can also leave unresolved He4 gradients.
 // The third case reproduces an evolution failure at a trace-He boundary.
 const std::array<std::array<double,10>,4> cases{{
 {11.194442944388559,4.0140572793315208,0.99999999999995637,4.3446745120768268e-14,1.8501974700038406e-16,11.176610325107879,3.9787128997547798,0.99999999999995948,4.041346672672761e-14,1.0967367209060386e-16},
 {11.096837321990273,3.837836243491247,0.99999999999996747,3.2247387874146398e-14,2.8214674737068859e-16,11.074627321571418,3.8030760731722948,0.99999999999996847,3.1194851428973045e-14,3.3548247038140087e-16},
 {11.088509243733608,3.8385093208614696,0.99999999999999623,3.7452899641124248e-15,2.9468319613107479e-17,11.067293516777376,3.8037129752764316,0.99999999999999623,3.6023675090078456e-15,1.7239077471768668e-16},
 // A cold liquid face from the 530 K model: the remaining non-H fraction
 // lies below the fluid mixing resolution, not the microscopic inventory.
 {11.349797264201278,6.4406984377693313,0.99999999999999833,3.4694193175472738e-16,1.3183926051830075e-15,11.348113457485525,6.4114182989553852,0.999999999999997,1.7922479338431547e-15,1.205354232644768e-15}
 }};
 unsigned failures=0,queries=0;set_composition_buoyancy_reuse(1e-4);
 for(const auto& x:cases)for(int it=-5;it<=5;++it)for(int ir=-3;ir<=3;++ir){
  Point lo{std::log(1e9),x[1]+ir*7e-6,x[0]+it*3e-6,0},hi{std::log(1.01e9),x[6]+ir*7e-6,x[5]+it*3e-6,0};
  set_composition_buoyancy_reuse(1e-4);
  auto a=material(x[2],x[3],x[4]),b=material(x[7],x[8],x[9]);++queries;
  try{const auto f=transport.face(0,1e32,1.001e32,lo,a,hi,b);
    if(f.mass_conductance!=0||f.heat_luminosity!=0)throw std::runtime_error("stable face acquired mixing");
  }catch(const std::exception&e){if(++failures<4)std::cerr<<e.what()<<'\n';}
 }
 // The contracting warm star crosses rho=300 with a decreasing He3 profile
 // but two stabilizing diffusion eigenmodes. Its electrons are not strongly
 // degenerate. Classify stability before requesting the cold viscosity fit.
 for(double shift:{-2e-5,0.,2e-5}) {
  Point lo{21.36296080032768,5.743389419506081,15.446016763068776+shift,1.878838669616392e30};
  Point hi{21.370396978591394,5.663933761059802,15.432021252359453+shift,1.9418319680855823e30};
  auto a=material(.7295852374103184,.019073975157703416,.25134078743197813);
  auto b=material(.7845446111242108,.018737270168137542,.19671811870765166);
  ++queries;
  try {
   const auto f=transport.face(414,1.9327975141676084e32,1.9347306940438948e32,lo,a,hi,b);
   if(f.mass_conductance!=0 || f.heat_luminosity!=0)
    throw std::runtime_error("stabilizing warm modes acquired mixing");
  }catch(const std::exception&e){++failures;std::cerr<<e.what()<<'\n';}
 }
 // A resolved destabilizing gradient outside the material range must still
 // refuse; this change supplies no cool-atmosphere mixing prescription.
 for(double amplitude:{1e-9,1e-7}) {
  const auto&x=cases[0];Point lo{std::log(1e9),x[1],x[0],0},hi{std::log(1.01e9),x[6],x[5],0};
  auto a=material(1-2*amplitude,amplitude,amplitude),b=material(1-3*amplitude,2*amplitude,amplitude);
  bool refused=false;try{transport.face(0,1e32,1.001e32,lo,a,hi,b);}catch(const std::domain_error&){refused=true;}
  if(!refused){++failures;std::cerr<<"resolved instability was suppressed\n";}
 }
 // A dense, ionized H-rich face below 120 kK remains an active liquid
 // instability. The EOS quantum limit still rejects sufficiently cold trials.
 ConstantRadiation constant;BrownFingeringTransport cold(eos,constant,base,col,OscillatoryMixing::growth_squared);
 for(double scale:{.9,.8,.7,.65,.64,.60,.59,.58,.45,.30}) {
  Point lo{21.165603919388833,6.833333611894318,11.726500180576595+std::log(scale),6.1127900473684186e26};
  Point hi{21.170643797255362,6.8052882453780255,11.724535611766834+std::log(scale),6.1278682066601316e26};
  auto a=material(.99994980028111979,4.9735371667703596e-5,4.643472125025384e-7);
  auto b=material(.99994929786654618,5.0235425225314747e-5,4.6670822850238615e-7);
  bool refused=false;
  try{const auto f=cold.face(409,1.9223496009829335e32,1.9245518375458182e32,lo,a,hi,b);
    if(!(f.diffusivity>0 && f.mass_conductance>0 && f.heat_luminosity<0)){
      ++failures;std::cerr<<"cold inverse gradient has no mixing response\n";
    }
  }catch(const std::domain_error&){refused=true;}
  // Pressure ionization admits the 56 kK face; the 37 kK face exceeds
  // this EOS option's hydrogen quantum limit.
  if(refused!=(scale<.4)){++failures;std::cerr<<"cold mixing material range is wrong\n";}
 }
 // The 529 K model's weak inverse gradient is stable well below85kK.
 // This checks the diffusion competition, not an imposed zero mixing flux.
 for(double scale:{.999,.95,.94}) {
  Point lo{21.211389547496136,6.5568250490430202,11.352913718747978,2.288035639393811e+26};lo.lnT+=std::log(scale);
  auto a=material(0.99999999999999478,4.2085269800198078e-15,1.0095212357184279e-15);
  Point hi{21.215825107302184,6.5279565365474133,11.351366776387835,2.292760135483143e+26};hi.lnT+=std::log(scale);
  auto b=material(0.9999999999999708,2.821968213538036e-14,9.7918341226125681e-16);
  ++queries;
  try {const auto f=cold.face(419,1.9419573543241833e+32,1.9436415353820893e+32,lo,a,hi,b);
   if(f.diffusivity!=0 || f.mass_conductance!=0 || f.heat_luminosity!=0)
    throw std::runtime_error("cold weak inverse gradient incorrectly mixes");
  }catch(const std::exception&e){++failures;std::cerr<<e.what()<<'\n';}
  if(scale<.96) {
   lo.lnrho+=std::log(.82);hi.lnrho+=std::log(.82);
   try { const auto f=cold.face(419,1.9419573543241833e+32,1.9436415353820893e+32,lo,a,hi,b);
     if(f.mass_conductance!=0 || f.heat_luminosity!=0)
       throw std::runtime_error("trace-ion stability acquired mixing");
   }catch(const std::exception&e){++failures;std::cerr<<e.what()<<'\n';}
  }
 }
 // Trace helium below the nonlinear mixing temperature floor. Microscopic
 // diffusion stabilizes this face, even with an inverse composition gradient.
 // Artificially faster thermal diffusion removes that margin and must either
 // produce mixing or refuse an unsupported nonlinear calculation.
 {
  Point lo{21.211389547496136,6.5568250490430202,11.352913718747978+std::log(.9),0};
  Point hi{21.215825107302184,6.5279565365474133,11.351366776387835+std::log(.9),0};
  auto a=material(.99999999999999478,4.2085269800198078e-15,1.0095212357184279e-15);
  auto b=material(.9999999999999708,2.821968213538036e-14,9.7918341226125681e-16);
  try {const auto f=cold.face(419,1.9419573543241833e32,1.9436415353820893e32,lo,a,hi,b);
    if(f.heat_luminosity!=0 || f.mass_conductance!=0)
      throw std::runtime_error("cold trace helium incorrectly mixes");
  }catch(const std::exception&e){++failures;std::cerr<<e.what()<<'\n';}
  struct FastHeat:Opacity {OpacityState eval(double,double,const Composition&)const override{return {1e-20,0,0};}
    const char* name()const override{return "rapid thermal diffusion test";}} fast_heat;
  BrownFingeringTransport fast(eos,fast_heat,base,col,OscillatoryMixing::growth_squared);
  bool refused=false;bool mixes=false;try {const auto f=fast.face(419,1.9419573543241833e32,1.9436415353820893e32,lo,a,hi,b);mixes=f.mass_conductance>0 && f.heat_luminosity<0;}
  catch(const std::domain_error&){refused=true;}
  if(!refused&&!mixes){++failures;std::cerr<<"trace abundance cutoff suppressed a resolved instability\n";}
 }
 // The He-rich liquid beneath the H layer remains supported at higher
 // density. Cooling it at fixed composition must not erase its inverse gradient.
 for(double scale:{.95,.85,.75,.65,.5,.3}) {
  Point lo{21.127136591460978,7.850651601999175,11.523755525352723+std::log(scale),3.0819505199908491e+26};
  Point hi{21.129800464842752,7.8255874913799826,11.522679223369625+std::log(scale),3.0854534781756262e+26};
  auto a=material(4.4770249127387983e-05,1.8591809839098253e-05,0.99993663794103349),b=material(4.472428296231806e-05,1.8606989750215133e-05,0.99993666872728748);
  bool refused=false;try {const auto f=cold.face(398,1.8942300355186971e+32,1.8970925167431666e+32,lo,a,hi,b);
   if(!(f.diffusivity>0 && f.mass_conductance>0 && f.heat_luminosity<0)) {
    ++failures;std::cerr<<"dense He-rich inverse gradient lost its mixing response\n";
   }
  }catch(const std::domain_error&){refused=true;}
  // The pressure-ionized 51 kK mixture is supported; at 30 kK the
  // dilute hydrogen exceeds the selected quantum limit.
  if(refused!=(scale<.4)){++failures;std::cerr<<"dense He-rich mixing domain is wrong\n";}
 }
 set_composition_buoyancy_reuse(0);
 std::cout<<queries<<" stable or unresolved faces, "<<failures<<" failures\n";return failures?1:0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}

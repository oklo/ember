#include "ember/eos_variable_metal.hpp"
#include "ember/fingering_transport.hpp"
#include "ember/opacity_radiative.hpp"
#include "ember/convection.hpp"
#include "ember/opacity_conductive_interior.hpp"
#include "ember/conduction_table.hpp"
#include "ember/convective_material_heat.hpp"
#include "ember/envelope_transport.hpp"
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
using namespace ember;

int main(int argc,char**argv)try {
 const bool transition=argc>1 && std::string(argv[1])=="--transition";
 const bool phase_only=argc>1 && std::string(argv[1])=="--phase";
 const bool reuse_only=argc>1 && std::string(argv[1])=="--reuse";
 const int offset=transition||phase_only||reuse_only;
 const char* configuration=argc>1+offset?argv[1+offset]:std::getenv("EMBER_LIFETIME_CONFIG");
 if(!configuration){std::cout<<"requires a lifetime configuration with runtime tables\n";return 77;}
 std::map<std::string,std::string> cfg;std::ifstream input(configuration);std::string key,value;
 while(input>>key>>std::quoted(value))cfg[key]=value;
 ColdHeliumOptions o;o.mixture_phase=true;o.liquid_continuation_gamma=200;o.dense_transition=true;o.deep_solid=true;
 VariableMetalHelmholtzEos eos(cfg.at("eos"),HelmholtzTableEos::Mixture::allow_documented_proxy,
  VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic,{},true,o,
  VariableMetalHelmholtzEos::IsotopeInterpolation::number_density);
 RadiativeOpacity raw({cfg.at("opacity_low"),cfg.at("opacity_warm"),cfg.at("opacity_bridge"),cfg.at("opacity_hot"),cfg.at("opacity_cold_dense")},
  {cfg.at("opacity_hydrogen_response"),0,.16,1,3.5,6.6});
 TabulatedConduction conduction(cfg.at("conduction"));
 auto domain=ConductiveInteriorOpacity::Domain{};domain.minimum_T=std::pow(10.,5.7);
 ConductiveInteriorOpacity interior(raw,conduction,.001,1,domain);
 ConductiveInteriorOpacity radiation(interior,conduction,.003,1,ConductiveInteriorOpacity::ionized_hydrogen_envelope_domain());
 ScreenedCollisionTransport collisions(cfg.at("collisions"));
 ScreenedMetalMicroscopicTransport base(eos,collisions,true,5e4,{true,true,true},true);
 base.use_phase_mobility(o,.01);
 driver::ConvectiveMaterialHeat material_heat(eos,conduction);
 EnvelopeTransport envelope_heat(material_heat,base,2e6,3e6);
 BrownFingeringTransport transport(eos,radiation,envelope_heat,collisions,OscillatoryMixing::growth_squared);
 set_composition_buoyancy_reuse(0);
 std::ifstream fixture(std::string(EMBER_TEST_DATA_DIR)+(transition?"/cooling_transition_fingering_faces.dat":"/cold_fingering_faces.dat"));
 unsigned faces=0,entries=0,failures=0,phase_faces=0;double worst=0;
 std::size_t index;double ml,mh;
 while(fixture>>index>>ml>>mh) {
  Point lo,hi;Composition a,b;
  for(int side=0;side<2;++side) {
   auto& y=side?hi:lo;auto& c=side?b:a;
   fixture>>y.lnr>>y.lnrho>>y.lnT>>y.L;
   for(auto& x:c.X)fixture>>x;
   CNAbundances cn;for(auto& x:cn)fixture>>x;
   c.cn_molality=cn;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
   c.cn_mass_convention=CNMassConvention::explicit_metal_mass;
  }
  if(!fixture)throw std::runtime_error("incomplete fingering fixture");
  ++faces;
  MetalCNFaceResponse derivative;
  transport.add_mixing_flux(derivative,index,ml,mh,lo,a,hi,b,true);
  const auto f=transport.face(index,ml,mh,lo,a,hi,b);
  if(!transition && (index==408)!=(f.mass_conductance==0))throw std::runtime_error("fixture mixing classification changed");
  transport.select_jacobian(BrownFingeringTransport::Jacobian::frozen_coefficients);
  MetalCNFaceResponse frozen;
  transport.add_mixing_flux(frozen,index,ml,mh,lo,a,hi,b,true);
  transport.select_jacobian(BrownFingeringTransport::Jacobian::full);
  if(frozen.rate!=derivative.rate)throw std::runtime_error("frozen Jacobian changed the physical mixing flux");
  if(f.mass_conductance!=0) {
    // The direct H/He block and summed CN rows must retain the same fixed
    // transport tensor; individual CN species retain their donor fractions.
    for(unsigned row=0;row<3;++row)for(unsigned col=0;col<6;++col) {
      double left=0,right=0;
      if(row<2){left=frozen.dleft[row][col];right=frozen.dright[row][col];}
      else for(unsigned k=2;k<6;++k){left+=frozen.dleft[k][col];right+=frozen.dright[k][col];}
      const double expected=f.mixing_conductance[row][col<2?col:2];
      const double scale=std::max(1.,std::abs(expected));
      if(std::abs(left-expected)>1e-10*scale || std::abs(right+expected)>1e-10*scale)
        throw std::runtime_error("frozen Jacobian does not conserve the total-metal transport response");
    }
  }
  if(f.mass_conductance==0)continue;
  if(reuse_only) {
    transport.select_jacobian_reuse(.01,index+1);
    auto eval=[&](const Composition& ca,const Composition& cb,const Point& yl) {
      MetalCNFaceResponse r;transport.add_mixing_flux(r,index,ml,mh,yl,ca,hi,cb,true);return r;
    };
    const auto anchor=eval(a,b,lo),repeat=eval(a,b,lo);
    if(transport.jacobian_reuse_formed()!=1 || transport.jacobian_reuse_hits()!=1
        || repeat.rate!=anchor.rate || repeat.dleft!=anchor.dleft || repeat.dright!=anchor.dright)
      throw std::runtime_error("identical face did not reuse the Jacobian");
    auto perturbed=a;
    const double change=1e-4*a.X[2];perturbed.X[0]-=change;perturbed.X[2]+=change;
    const auto reused=eval(perturbed,b,lo);
    MetalCNFaceResponse exact;transport.add_mixing_flux(exact,index,ml,mh,lo,perturbed,hi,b,false);
    if(transport.jacobian_reuse_hits()!=2 || reused.rate!=exact.rate)
      throw std::runtime_error("lagged Jacobian reused a physical flux");
    if(reused.dleft!=anchor.dleft || reused.dright!=anchor.dright)
      throw std::runtime_error("close abundances did not reuse the derivatives");
    // A small absolute change to trace dependent He4 can exceed the relative
    // limit while all transported abundances appear almost identical.
    auto helium=a;helium.X[0]-=.1*a.X[2];helium.X[2]*=1.1;
    eval(helium,b,lo);
    if(transport.jacobian_reuse_formed()!=2)throw std::runtime_error("dependent helium did not invalidate reuse");
    eval(a,b,lo);
    const auto count=transport.jacobian_reuse_formed();
    auto shifted=lo;shifted.L=std::nextafter(lo.L,std::numeric_limits<double>::infinity());
    eval(a,b,shifted);
    if(transport.jacobian_reuse_formed()!=count+1)throw std::runtime_error("structure change reused old derivatives");
    auto grouped=a;grouped.inert_group_shares=std::array<double,4>{.5,.1,.2,.2};
    const auto group_count=transport.jacobian_reuse_formed();eval(grouped,b,lo);
    if(transport.jacobian_reuse_formed()!=group_count+1)throw std::runtime_error("metal groups did not invalidate reuse");
    grouped.inert_group_shares->at(0)-=.01;grouped.inert_group_shares->at(2)+=.01;
    eval(grouped,b,lo);
    if(transport.jacobian_reuse_formed()!=group_count+2)throw std::runtime_error("changed group proportions reused derivatives");
    transport.select_pattern_metal_mixture(false);
    eval(grouped,b,lo);
    if(transport.jacobian_reuse_formed()!=group_count+3)throw std::runtime_error("configuration setter did not invalidate reuse");
    for(double invalid:{-.1,.11,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity()}) {
      bool refused=false;try{transport.select_jacobian_reuse(invalid,index+1);}catch(const std::invalid_argument&){refused=true;}
      if(!refused)throw std::runtime_error("invalid reuse radius accepted");
    }
    eval(a,b,lo);
    const auto before_refresh=transport.jacobian_reuse_formed();
    const MicroscopicTransport& provider=transport;
    provider.invalidate_derivative_reuse();
    const auto refreshed=eval(a,b,lo);
    if(transport.jacobian_reuse_formed()!=before_refresh+1
        || refreshed.rate!=anchor.rate || refreshed.dleft!=anchor.dleft || refreshed.dright!=anchor.dright)
      throw std::runtime_error("species refresh did not rebuild exact face derivatives");
    transport.select_jacobian_reuse(0,0);const auto unlagged=eval(a,b,lo);
    if(unlagged.rate!=anchor.rate || unlagged.dleft!=anchor.dleft || unlagged.dright!=anchor.dright)
      throw std::runtime_error("disabled reuse changed exact evaluation");
    ++entries;continue;
  }
  if(phase_only) {
  ++phase_faces;
  // The actual cold liquid response survives a selected phase EOS. A solid
  // on either side closes only the macroscopic mixing channel; microscopic
  // species transport, conduction and the heat carried by those species stay.
  BrownFingeringTransport phase(eos,radiation,envelope_heat,collisions,OscillatoryMixing::growth_squared);
  phase.exclude_solid([&](double T,double rho,const Composition& c) {
    return cold_helium_solid_response(T,rho,c,o)[0];
  });
  const auto liquid=phase.face(index,ml,mh,lo,a,hi,b);
  if(liquid.mass_conductance!=f.mass_conductance || liquid.heat_luminosity!=f.heat_luminosity
      || liquid.mixing_conductance!=f.mixing_conductance)
    throw std::runtime_error("selected EOS changed a liquid fixture");
  for(int solid_side:{0,1}) {
    phase.exclude_solid([&](double T,double,const Composition&) {
      return (T==std::exp(solid_side?hi.lnT:lo.lnT))?1.:0.;
    });
    MetalCNFaceResponse blocked;
    phase.add_mixing_flux(blocked,index,ml,mh,lo,a,hi,b,true);
    const auto closed=phase.face(index,ml,mh,lo,a,hi,b);
    if(closed.mass_conductance!=0 || closed.heat_luminosity!=0
        || blocked.rate!=MetalCNVector{} || blocked.dleft!=MetalCNMatrix{}
        || blocked.dright!=MetalCNMatrix{})
      throw std::runtime_error("liquid mixing crossed a solid endpoint");
    // Use a constant solid callback so finite-difference thermal evaluations
    // also remain in the same phase for this preservation check.
    phase.exclude_solid([](double,double,const Composition&){return 1.;});
    const MetalSpeciesVector rates{1e10,2e9,0};
    const auto h=phase.heat_with_total_metal_rate(index,ml,mh,lo,a,hi,b,rates,true);
    const auto expected=envelope_heat.heat_with_total_metal_rate(index,ml,mh,lo,a,hi,b,rates,true);
    if(h.carried_luminosity!=expected.carried_luminosity || h.conductivity!=expected.conductivity
        || h.dcarried_lo!=expected.dcarried_lo || h.dcarried_hi!=expected.dcarried_hi
        || h.dconductivity_lo!=expected.dconductivity_lo || h.dconductivity_hi!=expected.dconductivity_hi
        || h.total_rate_enthalpy!=expected.total_rate_enthalpy
        || h.total_metal_rate_enthalpy!=expected.total_metal_rate_enthalpy)
      throw std::runtime_error("solid exclusion changed microscopic heat or conduction");
    const auto species=phase.species(index,ml,mh,lo,a,hi,b,true);
    const auto native=envelope_heat.species(index,ml,mh,lo,a,hi,b,true);
    if(species.rate!=native.rate || species.dleft!=native.dleft || species.dright!=native.dright)
      throw std::runtime_error("solid exclusion changed microscopic species transport");
  }
  for(double invalid:{-1.,2.,std::numeric_limits<double>::quiet_NaN()}) {
    phase.exclude_solid([=](double,double,const Composition&){return invalid;});
    bool refused=false;try{phase.face(index,ml,mh,lo,a,hi,b);}catch(const std::domain_error&){refused=true;}
    if(!refused)throw std::runtime_error("invalid phase weight accepted");
  }
  continue;
  }
  // The two fixtures cover trace-He4 precision and a sharply varying
  // mixing response during cooling. Independent perturbations check both
  // against changes in the actual composition flux.
  for(int side=0;side<2;++side)for(std::size_t col=0;col<2;++col) {
   const auto& c=side?b:a;const auto x=metal_cn_abundances(c);
   const std::array<double,2> fractions=transition?std::array<double,2>{1e-5,3e-6}:std::array<double,2>{.003,.01};
   for(double fraction:fractions) {
    const double h=std::min(3e-6*x[col],fraction*c.X[2]);
    auto xp=x,xm=x;xp[col]+=h;xm[col]-=h;
    const auto cp=metal_cn_composition(c,xp),cm=metal_cn_composition(c,xm);
    MetalCNFaceResponse plus,minus;
    transport.add_mixing_flux(plus,index,ml,mh,lo,side?a:cp,hi,side?cp:b,false);
    transport.add_mixing_flux(minus,index,ml,mh,lo,side?a:cm,hi,side?cm:b,false);
    for(std::size_t row=0;row<2;++row) {
     const double actual=(side?derivative.dright:derivative.dleft)[row][col];
     const double expected=(plus.rate[row]-minus.rate[row])/(xp[col]-xm[col]);
     const double error=std::abs(actual-expected)/std::max(std::abs(expected),1.);
     ++entries;worst=std::max(worst,error);
     if(error>(transition?.005:.05) || actual*expected<0) {
      ++failures;std::cerr<<"face "<<index<<" side "<<side<<" row "<<row<<" col "<<col
        <<" step fraction "<<fraction<<" derivative "<<actual<<" expected "<<expected<<" relative error "<<error<<'\n';
     }
    }
   }
  }
 }
 if(reuse_only) {
  if(faces!=4 || entries!=3)throw std::runtime_error("missing reuse regression faces");
  std::cout<<entries<<" active faces: exact residuals, reuse and invalidation checks pass\n";
  return 0;
 }
 if(phase_only) {
  if(faces!=4 || phase_faces!=3)throw std::runtime_error("missing phase regression faces");
  std::cout<<phase_faces<<" active liquid faces: solid endpoints block only macroscopic mixing; invalid phase weights refused\n";
  return 0;
 }
 if(faces!=(transition?2:4) || entries!=(transition?16:48))throw std::runtime_error("missing fingering regression faces");
 std::cout<<entries<<" flux derivative checks, maximum relative difference "<<worst<<", "<<failures<<" failures\n";
 return failures?1:0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}

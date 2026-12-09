#include "ember/separated_ion_phase.hpp"
#include "ember/constants.hpp"
#include "ember/cold_helium_base.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* what,double error=0) {
  if(!ok)++failures;
  std::printf("[%s] %s (%.4g)\n",ok?"PASS":"FAIL",what,error);
}
}
int main() {
  {
    // Native core at helium freezing: small equilibrium residuals previously
    // left the phase amount uncertain and amplified roundoff in internal E.
    Composition freezing;
    freezing.basis=AbundanceBasis::baryon_mass;
    freezing.metal_inventory=MetalInventory::gs98;
    freezing.X={3.1605623488337467e-07,8.731100757555232e-13,0.5267446290615284,0.0953072048396735,0.0010708674701086903,0.02634779023903103,0.21801777696576954,0.1325114153667809,0};
    freezing.inert_group_shares=std::array<double,4>{0.4125264662949872,0.10506944154243407,0.29787979639719364,0.1845242957653851};
    constexpr double baseT=135272.1690240176, density=52630.60850068188;
    double error=0;
    for(bool reuse:{false,true})for(double offset:{-5e-6,-2e-6,-.5e-6})for(double dh:{5e-8,2e-8}) {
      const double t=baseT*std::exp(offset),ions=reuse?1e-4:0,electrons=reuse?2.5e-5:0;
      const auto at=separated_ion_phase(t,density,freezing,ions,electrons);
      const auto lo=separated_ion_phase(t*std::exp(-dh),density,freezing,ions,electrons);
      const auto hi=separated_ion_phase(t*std::exp(dh),density,freezing,ions,electrons);
      const double slope=-t*(at.correction[0][1][0]+at.correction[0][2][0]);
      const double difference=(-t*std::exp(dh)*hi.correction[0][1][0]
          +t*std::exp(-dh)*lo.correction[0][1][0])/(2*dh);
      error=std::max(error,std::abs(difference/slope-1));
    }
    check(error<2e-4,"energy remains resolved through the narrow helium-freezing interval",error);
  }
  auto c=solar_scaled(4.5494012603885955e-7,.437986528843048);
  c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  const double y3=1.0111841681521133e-12;
  c.X[2]+=c.X[1]-y3;c.X[1]=y3;
  // Native enriched core; shares are supplied by the paired stellar state.
  c.inert_group_shares=std::array<double,4>{0.38652968534379417,0.099581052597342665,0.33413926766437252,0.17974999439449044};
  constexpr double rho=51637.011348700864;
  const auto warm=separated_ion_phase(2e6,rho,c);
  bool zero=warm.solid[0]==0;
  for(const auto& j:warm.correction)for(const auto& row:j)for(double x:row)zero=zero&&x==0;
  check(zero,"homogeneous liquid has exactly zero phase correction");
  // Independent pressure-balanced prototype, using the same physical branches.
  const double temperatures[]={1.5e6,8e5,2e5,1e5};
  const double solids[]={.10353470350579362,.1169723617787357,.2847908630310931,.999994658681681};
  for(unsigned n=0;n<4;++n) {
    const auto a=separated_ion_phase(temperatures[n],rho,c);
    check(std::abs(a.solid[0]-solids[n])<2e-8,"common routines reproduce independent phase amounts",a.solid[0]-solids[n]);
    double reconstructed=0;
    const double light[]={c.h1(),c.X[1],c.X[2]};
    for(unsigned i=0;i<3;++i)reconstructed+=light[i]*(1-a.liquid_fraction[i]);
    for(std::size_t i=0;i<gs98_metals.size();++i)reconstructed+=c.Z()*c.metal_species_fraction(i)*(1-a.liquid_fraction[3+i]);
    check(std::abs(reconstructed-a.solid[0])<1e-12,"phase amounts preserve each species inventory");
    check(std::all_of(a.liquid_fraction.begin(),a.liquid_fraction.end(),[](double x){return std::isfinite(x)&&x>=0&&x<=1;}),
          "liquid fractions stay physical");
  }
  constexpr double T=8e5,h=1e-4;
  const auto a=separated_ion_phase(T,rho,c);
  double worst=0,solid_error=0;
  for(unsigned axis=0;axis<2;++axis) {
    const auto lo=separated_ion_phase(T*std::exp(axis==0?-h:0),rho*std::exp(axis==1?-h:0),c);
    const auto hi=separated_ion_phase(T*std::exp(axis==0?h:0),rho*std::exp(axis==1?h:0),c);
    for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j) {
      const double fd=(hi.correction[0][i][j]-lo.correction[0][i][j])/(2*h);
      const double exact=a.correction[0][i+(axis==0)][j+(axis==1)];
      worst=std::max(worst,std::abs(fd-exact)/constants::R_gas);
    }
    solid_error=std::max(solid_error,std::abs((hi.solid[0]-lo.solid[0])/(2*h)-a.solid[1+axis]));
  }
  check(worst<1e-5,"thermal/density response differentiates the same equilibrium potential",worst);
  check(solid_error<1e-5,"frozen fraction response matches independent equilibrium solutions",solid_error);
  {
    // The five material variables are obtained from two-variable ion and
    // electron potentials. Check the composition chain rule independently,
    // including the mixed thermal/composition and composition Hessian terms.
    auto material=c;material.X[2]+=material.X[0]+material.X[1]-5e-6-2e-4;
    material.X[0]=5e-6;material.X[1]=2e-4;
    const auto at=separated_ion_phase(5e5,rho,material);
    double error=0;
    const unsigned channels[3][3]={{4,5,6},{5,7,8},{6,8,9}};
    for(unsigned axis=0;axis<3;++axis) {
      const double step=axis==0?1e-7:1e-5;
      auto shift=[&](double dx) {
        auto shifted=material;shifted.X[2]-=dx;
        if(axis<2)shifted.X[axis]+=dx;
        else for(unsigned s=3;s<8;++s)shifted.X[s]*=(material.Z()+dx)/material.Z();
        return separated_ion_phase(5e5,rho,shifted);
      };
      const auto lo=shift(-step),hi=shift(step);
      for(unsigned t=0;t<2;++t) {
        error=std::max(error,std::abs((hi.correction[0][t][0]-lo.correction[0][t][0])/(2*step)
              -at.correction[1+axis][t][0])/constants::R_gas);
        for(unsigned other=0;other<3;++other)
          error=std::max(error,std::abs((hi.correction[1+other][t][0]-lo.correction[1+other][t][0])/(2*step)
                -at.correction[channels[axis][other]][t][0])/constants::R_gas);
      }
    }
    check(error<3e-4,"composition responses differentiate the same phase potential",error);
  }
  ColdHeliumOptions selection;selection.enriched_core=true;selection.separated_core_phase=true;
  selection.mixture_phase=true;selection.liquid_continuation_gamma=200;
  const auto integrated=enriched_core_options(selection);
  auto liquid=integrated;liquid.separated_core_phase=false;
  const auto material=cold_helium_material_jets(T,rho,c,10,integrated);
  const auto reference=cold_helium_material_jets(T,rho,c,10,liquid);
  double correction_error=0;
  for(unsigned k=0;k<10;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j) {
    const double got=material[k][i][j]-reference[k][i][j],want=a.correction[k][i][j];
    correction_error=std::max(correction_error,std::abs(got-want)/(1+std::abs(want)));
  }
  check(correction_error<1e-6,"selected core adds the phase potential exactly once",correction_error);
  const auto frozen=cold_helium_solid_response(T,rho,c,selection);
  check(std::abs(frozen[0]-a.solid[0])<1e-10,"transport sees the selected core solid fraction");
  const auto warm_core=cold_helium_solid_response(3e6,rho,c,selection);
  check(warm_core[0]==0,"the phase overlap preserves the warm liquid");
  const auto outside=cold_helium_solid_response(T,1.9e4,c,selection);
  check(outside[0]==0,"the new core phase is absent below its density overlap");
  {
    // The lower-density overlap retains degeneracy and the same ionic fits.
    // Check actual material stability and derivatives, including the warm
    // matching temperature that formerly stalled the crystal pressure solve.
    double response_error=0;
    for(double r:{20010.,25000.,29990.})for(double t:{1.01e5,2e5,8e5,3e6}) {
      const auto f=cold_helium_material_jets(t,r,c,1,integrated)[0];
      const auto e=helmholtz_response(t,r,f).state;
      check(e.P>0 && e.cv>0 && e.chiRho>0 && e.delta>0,"extended core material is stable",t);
      constexpr double step=2e-5;
      for(unsigned axis=0;axis<2;++axis) {
        const auto lo=cold_helium_material_jets(t*std::exp(axis==0?-step:0),r*std::exp(axis==1?-step:0),c,1,integrated)[0];
        const auto hi=cold_helium_material_jets(t*std::exp(axis==0?step:0),r*std::exp(axis==1?step:0),c,1,integrated)[0];
        for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<2;++j) {
          const double numerical=(hi[i][j]-lo[i][j])/(2*step),analytic=f[i+(axis==0)][j+(axis==1)];
          response_error=std::max(response_error,std::abs(numerical-analytic)/std::max(constants::R_gas,std::abs(analytic)));
        }
      }
    }
    check(response_error<3e-5,"extended core material derivatives match differences",response_error);
    bool refused=false;
    try{(void)separated_ion_phase(T,19999.,c);}catch(const std::domain_error&){refused=true;}
    check(refused,"separated phases retain their lower-density limit");
  }
  for(double ion_grid:{1e-4,1e-3}) for(double electron_grid:{0.,2.5e-5,2.5e-4}) {
    // Compare the optional numerical approximation with exact phase answers,
    // including the full material response and transitions between grid cells.
    double pressure=0,heat=0,derivatives=0,solid=0,gradient=0;
    for(double temperature:{1.2e5,2e5,3.737e5,8e5,1.5e6,2e6,4.99e6}) {
      for(double shift:{-7e-5,0.,7e-5}) {
        const double t=temperature*std::exp(shift),r=rho*std::exp(.7*shift);
        const auto exact=separated_ion_phase(t,r,c);
        const auto cached=separated_ion_phase(t,r,c,ion_grid,electron_grid);
        const auto base=cold_helium_material_jets(t,r,c,10,liquid);
        const auto& e=exact.correction;const auto& b=cached.correction;
        pressure=std::max(pressure,std::abs(b[0][0][1]-e[0][0][1])
            /std::abs(base[0][0][1]+e[0][0][1]));
        heat=std::max(heat,std::abs(b[0][1][0]+b[0][2][0]-e[0][1][0]-e[0][2][0])
            /std::abs(base[0][1][0]+base[0][2][0]+e[0][1][0]+e[0][2][0]));
        solid=std::max(solid,std::abs(exact.solid[0]-cached.solid[0]));
        for(unsigned k=0;k<10;++k) {
          const unsigned order=k==0?0:(k<4?1:2);
          for(unsigned i=0;i+order<4;++i)for(unsigned j=0;i+j+order<4;++j)
            derivatives=std::max(derivatives,std::abs(b[k][i][j]-e[k][i][j])
                /(constants::R_gas+std::abs(base[k][i][j]+e[k][i][j])));
        }
      }
    }
    const auto cached=separated_ion_phase(T,rho,c,ion_grid,electron_grid);
    for(unsigned axis=0;axis<2;++axis) {
      const auto lo=separated_ion_phase(T*std::exp(axis==0?-h:0),rho*std::exp(axis==1?-h:0),c,ion_grid,electron_grid);
      const auto hi=separated_ion_phase(T*std::exp(axis==0?h:0),rho*std::exp(axis==1?h:0),c,ion_grid,electron_grid);
      for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<2;++j)
        gradient=std::max(gradient,std::abs((hi.correction[0][i][j]-lo.correction[0][i][j])/(2*h)
              -cached.correction[0][i+(axis==0)][j+(axis==1)])/constants::R_gas);
    }
    check(pressure<1e-8 && heat<1e-5,"phase-potential reuse preserves material pressure and heat capacity",std::max(pressure,heat));
    check(derivatives<(electron_grid>0?2.5e-3:1e-3),"phase-potential reuse bounds higher material derivatives",derivatives);
    check(solid<1e-8,"phase-potential reuse preserves the crystallized mass",solid);
    check(gradient<1e-5,"phase-potential reuse retains free-energy consistency through second derivatives",gradient);
    auto reused=integrated;reused.core_ion_spacing=ion_grid;reused.core_electron_spacing=electron_grid;
    const auto selected=cold_helium_material_jets(T,rho,c,10,reused);
    check(std::abs(selected[0][0][0]-reference[0][0][0]-cached.correction[0][0][0])<1e-6,
        "material provider uses the selected potential approximation");
    bool refused=false;
    try{(void)separated_ion_phase(T,rho,c,1e-2);}catch(const std::domain_error&){refused=true;}
    check(refused,"unassessed ion spacing is refused");
  }
  {
    bool refused=false;
    try{(void)separated_ion_phase(T,rho,c,0,1e-3);}catch(const std::domain_error&){refused=true;}
    check(refused,"unassessed electron spacing is refused");
    check(separated_ion_phase(T,rho,c).correction==a.correction,
        "default exact phase cache remains independent of both optional grids");
  }
  auto zero_he3=c;zero_he3.X[2]+=zero_he3.X[1];zero_he3.X[1]=0;
  const auto no_isotope=separated_ion_phase(T,rho,zero_he3);
  check(std::isfinite(no_isotope.correction[2][0][0]),"zero He3 does not require taking its ideal logarithm");
  bool rejected=false;
  try{(void)separated_ion_phase(9e4,rho,c);}catch(const std::domain_error&){rejected=true;}
  check(rejected,"unsupported colder mixture is rejected");
  auto wrong_reference=integrated;wrong_reference.liquid_continuation_gamma=175;
  rejected=false;
  try{(void)cold_helium_material_jets(T,rho,c,10,wrong_reference);}catch(const std::domain_error&){rejected=true;}
  check(rejected,"phase correction cannot subtract a different liquid reference");
  return failures?1:0;
}

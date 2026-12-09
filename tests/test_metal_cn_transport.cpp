#include "ember/metal_cn_transport.hpp"
#include "ember/constants.hpp"
#include "ember/convective_evolution_checks.hpp"
#include "../src/metal_cn_source.hpp"
#include "../src/flux_chain.hpp"
#include "ember/evolution_checkpoint.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

using namespace ember;
namespace {
Composition composition(double h,double conversion,double enrichment,double inert_factor=1) {
  auto c=solar_scaled(h,.02);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[1]=.001;c.X[2]-=.001;const auto y=initial_gs98_cn(c);
  c.cn_molality=CNAbundances{enrichment*y[0]*(1-conversion),enrichment*.03*y[0],enrichment*(y[2]+(conversion-.03)*y[0])};
  c=explicit_cn_material(c);auto v=metal_cn_abundances(c);v[5]*=inert_factor;
  return metal_cn_composition(c,v);
}
MetalSpeciesFaceResponse material_flux(const Composition& a,const Composition& b,double factor) {
  MetalSpeciesFaceResponse f;f.rate={factor*(.1+a.X[0]-b.X[0]),factor*.3*(a.X[1]-b.X[1]),factor*(.002+a.Z()-b.Z())};
  f.dleft[0][0]=factor;f.dright[0][0]=-factor;
  f.dleft[1][1]=.3*factor;f.dright[1][1]=-.3*factor;
  f.dleft[2][2]=factor;f.dright[2][2]=-factor;return f;
}
}
int main() {
  int checks=0,failures=0;double max_flux=0,max_source=0,max_balance=0,max_energy=0,max_stiff_mismatch=0;
  auto check=[&](bool ok,const char* label,double error=0){++checks;if(!ok){++failures;std::printf("FAIL %s %.4g\n",label,error);}};
  auto rejects=[](auto f){try{f();}catch(const std::exception&){return true;}return false;};
  {
    // A local linear solve can leave a small inventory error despite a small
    // correction. The constrained direction must remove it, including when
    // reaction derivatives couple the species; an absent species stays absent.
    using V=detail::FluxVector<3>;using M=detail::FluxMatrix<3>;
    std::vector<M> storage(3);std::vector<V> weights(3),direction(3);
    const V residual{2e-11,-3e-11,0};
    for(std::size_t i=0;i<3;++i) {
      const double index=static_cast<double>(i),mass=.2+.1*index;
      storage[i][0]={mass+.03,-.02,0};storage[i][1]={-.03,mass+.02,0};storage[i][2][2]=mass;
      weights[i]={.1+.2*index,.6-.1*index,0};direction[i]={1e-8*(index+1),-1e-8*(3-index),0};
    }
    const auto constrained=detail::conserve_flux_inventory<3>(storage,weights,residual,direction);
    auto balance=residual;
    for(std::size_t i=0;i<3;++i) {
      const auto d=detail::flux_product(storage[i],constrained[i]);
      for(std::size_t k=0;k<3;++k)balance[k]+=d[k];
      check(constrained[i][2]==0,"inventory direction leaves absent species unchanged");
    }
    for(double b:balance)check(std::abs(b)<1e-23,"linearized inventory constraint",b);
    const auto again=detail::conserve_flux_inventory<3>(storage,weights,residual,constrained);
    for(std::size_t i=0;i<3;++i)for(std::size_t k=0;k<3;++k)
      check(std::abs(again[i][k]-constrained[i][k])<1e-23,"already conservative direction retained");
  }
  {
    // Summing many individually sub-tolerance increments must still evolve
    // diffusion. Global inventory alone cannot detect an omitted redistribution.
    Model m;m.M=10;m.m={1,10};
    auto c=solar_scaled(.4,.02);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
    c.cn_molality=initial_gs98_cn(c);c=explicit_cn_material(c);
    m.comp={c,c};auto v=metal_cn_abundances(c);v[0]=.6;m.comp[1]=metal_cn_composition(c,v);
    m.y={{0,0,std::log(1e4),1},{std::log(2.),0,std::log(1e4),1}};
    const auto w=nodal_mass_weights(m);const double k=1e-4,dt=1.;
    const double mean=(w[0]*.4+w[1]*.6)/m.M,lambda=k*(1/w[0]+1/w[1]);
    const MetalCNFlux flux=[&](std::size_t,const Composition& a,const Composition& b,bool der){
      MetalCNFaceResponse f;f.rate[0]=k*(a.X[0]-b.X[0]);
      if(der){f.dleft[0][0]=k;f.dright[0][0]=-k;}return f;};
    SpeciesTransportOptions opts;opts.abundance_tolerance=3e-5;opts.integrated_balance_tolerance=5e-11;
    const PPCNNetwork network;const MixingRegions regions{{0,1},{1,2}};
    constexpr int count=1000;
    for(int step=0;step<count;++step)m.comp=burn_metal_cn_and_diffuse(m,m,network,regions,flux,dt,opts).composition;
    const double contrast=-.2/std::pow(1+dt*lambda,count);
    const double expected=mean+w[1]/m.M*contrast;
    check(std::abs(m.comp[0].X[0]-expected)<1e-11,"small diffusion steps retain their cumulative physical change");
    check(std::abs((w[0]*m.comp[0].X[0]+w[1]*m.comp[1].X[0])/m.M-mean)<1e-13,
          "small diffusion steps conserve total hydrogen");
    {
      // A deliberately overestimated diffusion derivative produces partial
      // Newton updates. Taking one of them is not enough to resolve a small
      // physical increment; continue reducing its remaining correction.
      auto slow=m;auto left=metal_cn_abundances(slow.comp[0]),right=left;
      left[0]=.4;right[0]=.40001;
      slow.comp[0]=metal_cn_composition(c,left);slow.comp[1]=metal_cn_composition(c,right);
      const MetalCNFlux slow_flux=[](std::size_t,const Composition& a,const Composition& b,bool der){
        MetalCNFaceResponse f;f.rate[0]=a.X[0]-b.X[0];
        if(der){f.dleft[0][0]=10;f.dright[0][0]=-10;}return f;};
      const auto advanced=burn_metal_cn_and_diffuse(slow,slow,network,regions,slow_flux,dt,opts);
      const double average=(w[0]*.4+w[1]*.40001)/m.M;
      const double exact=average+(w[1]/m.M)*(-.00001)/(1+dt*(1/w[0]+1/w[1]));
      check(advanced.iterations>1,"partial first update cannot end the diffusion solve");
      check(std::abs(advanced.composition[0].X[0]-exact)<.05*std::abs(exact-.4),
            "small increment is resolved despite an overestimated derivative");
    }
    // A sufficiently accurate starting guess needs no redundant Newton update.
    auto guess=m.comp;const double next_contrast=(guess[0].X[0]-guess[1].X[0])/(1+dt*lambda);
    for(std::size_t i=0;i<2;++i){auto x=metal_cn_abundances(guess[i]);x[0]=mean+(i==0?w[1]:-w[0])/m.M*next_contrast;guess[i]=metal_cn_composition(guess[i],x);}
    opts.initial_guess=guess;
    const auto solved=burn_metal_cn_and_diffuse(m,m,network,regions,flux,dt,opts);
    check(solved.iterations==0,"converged starting guess avoids an unnecessary species update");
  }
  auto old=solar_scaled(.4,.02);old.basis=AbundanceBasis::baryon_mass;old.metal_inventory=MetalInventory::gs98;
  old.X[1]=.01;old.X[2]-=.01;const auto initial=initial_gs98_cn(old);
  old.cn_molality=CNAbundances{.3*initial[0],.05*initial[0],initial[2]+.65*initial[0]};
  const auto before=cn_physical_ledger(old,*old.cn_molality);const auto converted=explicit_cn_material(old);
  const auto after=cn_physical_ledger(converted,*converted.cn_molality);
  check(before.hydrogen==after.hydrogen && before.helium3==after.helium3 && before.helium4==after.helium4,"material conversion preserves hydrogen and helium");
  check(before.molality==after.molality && std::abs(before.metal_fraction-after.metal_fraction)<1e-16,"material conversion preserves actual CN and total metals");
  check(explicit_cn_material(converted)==converted,"explicit composition conversion is idempotent");
  for(double z:{1e-50,1e-32,1e-12,.1}) {
    const CNAbundances y{z/12,0,0};
    const double rounded_low=std::nextafter(12*y[0],0.);
    check(cn_inert_metal_fraction(rounded_low,y)==0,"CN zero remainder tolerates one rounding step");
    check(rejects([&]{cn_inert_metal_fraction(z*(1-1e-12),y);}),"actual CN excess remains rejected");
    check(rejects([&]{cn_inert_metal_fraction(0,y);}),"nonzero CN cannot inhabit zero total metals");
    const double inert=cn_inert_metal_fraction(z,CNAbundances{z/24,0,0});
    check(std::abs(inert/z-.5)<1e-15,"positive inert-metal remainder unchanged");
  }
  // The GS98 material slots can be subnormal while the total metal mass
  // is still representable. Rescaling must not multiply two tiny abundances
  // before dividing, or demand impossible relative pattern precision.
  for(double z:{1e-200,1e-300,1e-310,1e-318,1e-321}) {
    MetalCNVector v{};v[0]=.3;v[1]=.001;v[5]=z;
    try {
      const auto tiny=metal_cn_composition(converted,v);
      check(std::abs(tiny.Z()-z)<=8*std::numeric_limits<double>::denorm_min()
            +1e-15*z,"subnormal metal inventory retained");
      v[5]=.5*z;const auto smaller=metal_cn_composition(tiny,v);
      check(smaller.Z()>0,"rescaling a trace reference does not erase metals");
      const auto face=common_metal_cn_flux({},tiny,smaller,false);
      check(face.rate==MetalCNVector{},"unchanged subnormal pattern admitted");
    }catch(const std::exception& e){std::printf("TRACE: %s\n",e.what());++failures;}
  }
  {
    auto changed=converted;const double shift=.001*changed.Z();
    changed.X[3]+=shift;changed.X[7]-=shift;
    check(rejects([&]{common_metal_cn_flux({},converted,changed,false);}),
          "resolved material pattern change is rejected");
  }
  // Trace He4 remains representable even when sum(independent) rounds to one.
  {
    MetalCNVector v{};v[0]=std::nextafter(1.,0.);v[1]=1-v[0]-1e-20;
    const auto c=metal_cn_composition(converted,v);
    check(c.X[2]>0 && c.X[2]<2e-20,"positive trace helium is not lost in the unit sum",c.X[2]);
    v[1]=1-v[0]+1e-20;
    check(rejects([&]{metal_cn_composition(converted,v);}),"negative trace helium is rejected without a floor");
  }
  auto left=composition(.2,.1,.7,.6),right=composition(.55,.8,1.3,1.4);
  const auto midpoint=mean_composition(left,right);
  const auto physical_left=metal_cn_abundances(left),physical_right=metal_cn_abundances(right);
  const auto physical_midpoint=metal_cn_abundances(midpoint);
  for(std::size_t k=0;k<METAL_CN_SIZE;++k)
    check(std::abs(physical_midpoint[k]-.5*(physical_left[k]+physical_right[k]))<2e-16,
        "face average preserves the actual isotope and inert-metal inventories");
  check(midpoint==mean_composition(right,left),"face composition is independent of endpoint order");
  auto incompatible=right;incompatible.cn_molality.reset();
  check(rejects([&]{mean_composition(left,incompatible);}),"face average rejects inconsistent CN inventory");
  incompatible=right;incompatible.cn_mass_convention=CNMassConvention::fixed_metal_proxy;
  check(rejects([&]{mean_composition(left,incompatible);}),"face average rejects mixed metal conventions");
  for(double sign:{-1.,1.}) {
    const auto base=material_flux(left,right,sign);const auto f=common_metal_cn_flux(base,left,right,true);
    double metals=0;for(std::size_t row=2;row<6;++row)metals+=f.rate[row];
    check(std::abs(metals-base.rate[2])<1e-15,"metal group flux partitions exactly among CN and inert mass");
    for(std::size_t side=0;side<2;++side)for(std::size_t col=0;col<6;++col) {
      const auto at=metal_cn_abundances(side?right:left);const double h=1e-5*std::max(at[col],1e-5);
      auto up=at,dn=at;up[col]+=h;dn[col]-=h;auto a=left,b=left,c=right,d=right;
      if(side){c=metal_cn_composition(right,up);d=metal_cn_composition(right,dn);}
      else{a=metal_cn_composition(left,up);b=metal_cn_composition(left,dn);}
      const auto plus=common_metal_cn_flux(material_flux(a,c,sign),a,c,false),minus=common_metal_cn_flux(material_flux(b,d,sign),b,d,false);
      for(std::size_t row=0;row<6;++row) {
        const double exact=side?f.dright[row][col]:f.dleft[row][col];
        const double e=std::abs((plus.rate[row]-minus.rate[row])/(2*h)-exact)/std::max(std::abs(exact),1e-5);
        max_flux=std::max(max_flux,e);check(e<2e-5,"six-species flux derivative",e);
      }
    }
  }
  PPCNNetwork nuclear;const double T=1.4e7,rho=300;
  const auto source=detail::metal_cn_source(T,rho,left,nuclear.pp(),nuclear.cn());
  for(std::size_t col=0;col<6;++col) {
    const auto at=metal_cn_abundances(left);const double h=1e-5*std::max(at[col],1e-5);auto up=at,dn=at;up[col]+=h;dn[col]-=h;
    const auto a=detail::metal_cn_source(T,rho,metal_cn_composition(left,up),nuclear.pp(),nuclear.cn());
    const auto b=detail::metal_cn_source(T,rho,metal_cn_composition(left,dn),nuclear.pp(),nuclear.cn());
    for(std::size_t row=0;row<6;++row) {
      const double exact=source.jacobian[row][col];const double e=std::abs((a.source[row]-b.source[row])/(2*h)-exact)/std::max(1e-24,std::abs(exact));
      max_source=std::max(max_source,e);check(e<2e-5,"physical CN source derivative",e);
    }
  }
  const auto mapped=nuclear.eval(T,rho,left);double zrate=0,sum=0;
  for(std::size_t k=0;k<NSPEC;++k){sum+=mapped.dXdt[k];if(k>=3)zrate+=mapped.dXdt[k];}
  check(std::abs(sum)<1e-12*std::abs(mapped.dXdt[0]),"mapped physical nuclear source conserves baryons");
  check(std::abs(zrate-(source.source[2]+source.source[3]+source.source[4]))<1e-28,"nuclear captures update actual total metal mass");
  Model model;model.M=10;model.m={1,4,10};model.comp={left,composition(.35,.5,1),right};
  model.y={{0,0,0,1},{std::log(2.),0,0,1},{std::log(3.),0,0,1}};const auto weights=nodal_mass_weights(model);
  {
    // Exact diffusive fluxes with a stale derivative pointing uphill. The
    // same iterate must be retried with a fresh Jacobian, without loosening
    // the equation or inventory tests or consuming a Newton update.
    auto cold=model;for(auto& y:cold.y){y.lnT=std::log(1e4);y.lnrho=0;}
    const MixingRegions regions{{0,1},{1,2},{2,3}};
    bool stale=true;std::size_t refreshes=0;
    const MetalCNFlux flux=[&](std::size_t,const Composition& a,const Composition& b,bool derivatives) {
      MetalCNFaceResponse f;f.rate[0]=a.X[0]-b.X[0];
      if(derivatives){f.dleft[0][0]=stale?-100.:1.;f.dright[0][0]=-f.dleft[0][0];}
      return f;
    };
    SpeciesTransportOptions options;options.abundance_tolerance=1e-12;options.max_iterations=2;
    options.max_backtracks=12; // Stop before roundoff can mimic descent along the wrong direction.
    check(rejects([&]{burn_metal_cn_and_diffuse(cold,cold,nuclear,regions,flux,2.,options);}),
        "stale uphill species direction is rejected");
    options.refresh_derivatives=[&]{++refreshes;stale=false;};
    const auto recovered=burn_metal_cn_and_diffuse(cold,cold,nuclear,regions,flux,2.,options);
    check(refreshes==1,"failed first iteration refreshes exactly once");
    options.refresh_derivatives={};
    const auto reference=burn_metal_cn_and_diffuse(cold,cold,nuclear,regions,flux,2.,options);
    for(std::size_t i=0;i<cold.size();++i)
      check(std::abs(recovered.composition[i].X[0]-reference.composition[i].X[0])<1e-12,
          "refreshed species solve matches exact-derivative solution");
    for(double b:recovered.integrated_balance)
      check(std::abs(b)<1e-14,"derivative refresh preserves integrated inventories",b);
    stale=true;refreshes=0;options.refresh_derivatives=[&]{++refreshes;};
    check(rejects([&]{burn_metal_cn_and_diffuse(cold,cold,nuclear,regions,flux,2.,options);}),
        "ineffective derivative refresh still rejects the step");
    check(refreshes==1,"ineffective refresh cannot retry indefinitely");
  }
  for(bool adaptive:{false,true})for(bool warm:{false,true})for(int mode=0;mode<4;++mode) {
    for(std::size_t i=0;i<3;++i){model.y[i].lnT=std::log(warm?1.2e7+1e6*static_cast<double>(i):1e4);model.y[i].lnrho=std::log(warm?300.:1.);}
    const double dt=warm?1e13:2.;const MixingRegions regions=mode==2?MixingRegions{{0,2},{2,3}}:MixingRegions{{0,1},{1,2},{2,3}};
    const MetalCNFlux flux=[&](std::size_t,const Composition& a,const Composition& b,bool derivatives) {
      return mode?common_metal_cn_flux(material_flux(a,b,1/dt),a,b,derivatives):MetalCNFaceResponse{};
    };
    SpeciesTransportOptions options;options.abundance_tolerance=1e-14;options.adaptive_line_search=adaptive;
    const std::vector<double> mixing(2,mode==1?.3/dt:(mode==3?1e12/dt:0.));
    const auto result=burn_metal_cn_and_diffuse(model,model,nuclear,regions,flux,dt,options,mixing);
    if(warm && mode==0) {
      auto separate=options;separate.abundance_tolerance=1e-6;
      const auto loose=burn_metal_cn_and_diffuse(model,model,nuclear,regions,flux,dt,separate,mixing);
      double loose_balance=0;for(double x:loose.integrated_balance)loose_balance=std::max(loose_balance,std::abs(x));
      check(loose_balance>1e-14,"independent-balance control must exercise a loose conservation residual",loose_balance);
      separate.integrated_balance_tolerance=1e-14;
      const auto bounded=burn_metal_cn_and_diffuse(model,model,nuclear,regions,flux,dt,separate,mixing);
      for(double x:bounded.integrated_balance)check(std::abs(x)<=1e-14,
          "looser local Newton accuracy must preserve the selected integrated balance",x);
      check(bounded.abundance_correction<=separate.abundance_tolerance,"independent local correction bound");
    }
    auto current=model;current.comp=result.composition;const auto reconstruction=reconstruct_metal_fluxes(current,model,nuclear,regions,result.boundary_fluxes,dt);
    MetalCNVector total{};double rest=0,heat=0;
    for(std::size_t i=0;i<3;++i) {
      const auto a=metal_cn_abundances(model.comp[i]),b=metal_cn_abundances(current.comp[i]);
      const auto reaction=detail::metal_cn_source(current.T(i),current.rho(i),current.comp[i],nuclear.pp(),nuclear.cn());
      for(std::size_t k=0;k<6;++k) {check(b[k]>=0,"positive physical abundance");total[k]+=weights[i]/model.M*(b[k]-a[k]-dt*reaction.source[k]);}
      check(current.comp[i].X[2]>=0,"positive physical helium");
      double delta=nuclear.rest_energy_correction(current.comp[i])-nuclear.rest_energy_correction(model.comp[i]);
      for(std::size_t k=0;k<NSPEC;++k)delta+=(current.comp[i].X[k]-model.comp[i].X[k])*(nuclides[k].A/mass_numbers[k]-1)*constants::c*constants::c;
      rest-=weights[i]*delta/dt;const auto n=nuclear.eval(current.T(i),current.rho(i),current.comp[i]);heat+=weights[i]*(n.eps+n.eps_neutrino);
    }
    for(double e:total){max_balance=std::max(max_balance,std::abs(e));check(std::abs(e)<3e-14,"global physical isotope and inert-metal balance",e);}
    for(const auto& cell:reconstruction.cell_balances)for(double e:cell) {
      check(std::abs(e)<3e-14,"reconstructed material continuity including extreme mixing",e);
      if(mode==3)max_stiff_mismatch=std::max(max_stiff_mismatch,std::abs(e));
    }
    if(warm){const double e=std::abs(rest/heat-1);max_energy=std::max(max_energy,e);check(e<2e-6,"nuclear heat agrees with changing physical rest mass",e);}
    if(mode)check(current.comp.front().Z()!=model.comp.front().Z(),"total metal mass actually redistributed");
    for(auto [a,b]:regions)for(std::size_t i=a+1;i<b;++i)check(current.comp[i]==current.comp[a],"mixed composition homogeneous");
  }
  // A small warm-start error can pass a loose abundance bound but carries
  // too much spurious binding energy for a faint remnant. Refine the solve;
  // do not project its final abundances or change its conservative equations.
  {
    auto cold=model;for(auto& y:cold.y){y.lnT=std::log(1e4);y.lnrho=std::log(1e-8);y.L=1e8;}
    // A nearly solved transport guess has a real step increment as well as
    // a small spurious inventory error; the binding test must still remove it.
    auto expected=cold.comp;
    for(std::size_t i=0;i<cold.size();++i) {
      auto v=metal_cn_abundances(expected[i]);
      v[0]+=(i==0?-.001:(i+1==cold.size()?.001:0.))/weights[i];
      expected[i]=metal_cn_composition(expected[i],v);
    }
    auto guess=expected;auto v=metal_cn_abundances(guess[1]);v[0]+=1e-9;
    guess[1]=metal_cn_composition(guess[1],v);
    const MetalCNFlux zero=[](std::size_t,const Composition&,const Composition&,bool){MetalCNFaceResponse f;f.rate[0]=.001;return f;};
    SpeciesTransportOptions loose;loose.initial_guess=guess;loose.abundance_tolerance=1e-6;
    const MixingRegions single{{0,1},{1,2},{2,3}};
    const auto control=burn_metal_cn_and_diffuse(cold,cold,nuclear,single,zero,1.,loose);
    check(control.composition[1].X[0]!=cold.comp[1].X[0],"control retains warm-start inventory error");
    loose.integrated_binding_tolerance=1.;
    const auto refined=burn_metal_cn_and_diffuse(cold,cold,nuclear,single,zero,1.,loose);
    for(std::size_t i=0;i<cold.size();++i)
      check(std::abs(refined.composition[i].X[0]-expected[i].X[0])<2e-16,
          "binding bound removes warm-start inventory error");
    EvolutionStep step;step.converged=true;step.model=cold;
    auto shifted=metal_cn_abundances(step.model.comp[1]);
    shifted[0]=std::nextafter(shifted[0],1.);
    step.model.comp[1]=metal_cn_composition(step.model.comp[1],shifted);
    const auto audit=driver::check_interval(cold,step,1.,nuclear,1e-14);
    check(std::abs(audit.mass_error_surface)>2e-7,"audit fixture exceeds a bare luminosity bound");
    check(audit.pass,"roundoff allowance applies consistently to the binding audit");
    shifted[0]+=1e-15;step.model.comp[1]=metal_cn_composition(step.model.comp[1],shifted);
    const auto bad_binding=driver::check_interval(cold,step,1.,nuclear,1e-14);
    check(bad_binding.maximum_species_error<1e-14 && !bad_binding.pass,
        "resolved binding error remains rejected below the species allowance");
    // The optional faint-star budget is expressed against radiated energy,
    // not an abundance tolerance, and still rejects a resolved excess.
    auto budget_model=cold;for(auto& y:budget_model.y)y.L=1e13;
    EvolutionStep budget_step;budget_step.converged=true;budget_step.model=budget_model;
    auto budget_v=metal_cn_abundances(budget_step.model.comp[1]);
    budget_v[0]+=1e-6;budget_step.model.comp[1]=metal_cn_composition(budget_step.model.comp[1],budget_v);
    const auto probe=driver::check_interval(budget_model,budget_step,1.,nuclear,1e-4);
    const double power=std::abs(probe.mass_error_surface)*budget_model.y.back().L;
    const double target_L=power/5e-4;
    for(auto& y:budget_model.y)y.L=target_L;
    budget_step.model.y=budget_model.y;
    check(!driver::check_interval(budget_model,budget_step,1.,nuclear,1e-4,2e-7,1e-6).pass,
        "tight budget rejects resolved binding error");
    check(driver::check_interval(budget_model,budget_step,1.,nuclear,1e-4,2e-7,1e-3).pass,
        "declared faint-star budget accepts sub-budget binding error");
    for(auto& y:budget_model.y)y.L=target_L/10;
    budget_step.model.y=budget_model.y;
    check(!driver::check_interval(budget_model,budget_step,1.,nuclear,1e-4,2e-7,1e-3).pass,
        "faint-star budget still rejects larger binding error");
    step.model=cold;step.luminosity_balance=1e-5;
    check(!driver::check_interval(cold,step,1.,nuclear,1e-14).pass,
        "roundoff allowance does not relax the first law");
  }
  // Seeding absent metals in a hydrogen-rich cell must not create negative He4.
  {auto seed_model=model;
   auto depleted=metal_cn_abundances(seed_model.comp.front());depleted[0]=1e-8;depleted[1]=1e-14;
   seed_model.comp.front()=metal_cn_composition(left,depleted);
   const MetalCNVector surface{.99,.0099999,0,0,0,0,0};
   seed_model.comp.back()=metal_cn_composition(right,surface);
   for(auto& y:seed_model.y){y.lnT=std::log(1e4);y.lnrho=0;}
   const MixingRegions regions{{0,1},{1,2},{2,3}};
   double maximum_core_H=0;
   const MetalCNFlux zero=[&](std::size_t face,const Composition& a,const Composition&,bool){
     if(face==0)maximum_core_H=std::max(maximum_core_H,a.X[0]);return MetalCNFaceResponse{};
   };
   SpeciesTransportOptions options;options.seed_present_species=true;
   try {
     const auto result=burn_metal_cn_and_diffuse(seed_model,seed_model,nuclear,regions,zero,1.,options);
     double error=0;
     for(std::size_t i=0;i<seed_model.size();++i) {
       const auto start=metal_cn_abundances(seed_model.comp[i]),next=metal_cn_abundances(result.composition[i]);
       for(std::size_t k=0;k<METAL_CN_SIZE;++k)error=std::max(error,std::abs(next[k]-start[k]));
       check(result.composition[i].X[2]>=0,"seeded solve preserves nonnegative helium");
     }
     check(error<1e-12,"positive starting guess adds no material to accepted state",error);
     check(maximum_core_H<=1.011e-8,"starting guess does not refill depleted core hydrogen",maximum_core_H);
   } catch(const std::exception& e) {
     std::printf("seed regression: %s\n",e.what());
     check(false,"positive starting guess reaches the unchanged state");
   }
  }
  // A uniform mixed region must remain uniform in the initial iterate,
  // including trace reference helium. Unequal nodal weights exercise rounding.
  {
    auto uniform=model;MetalCNVector v{};v[0]=std::nextafter(1.,0.);v[1]=(1-v[0])*.9;
    const auto c=metal_cn_composition(left,v);uniform.comp.assign(uniform.size(),c);
    for(auto& y:uniform.y){y.lnT=std::log(1e4);y.lnrho=0;}
    SpeciesTransportOptions options;options.initial_guess=uniform.comp;
    const MetalCNFlux zero=[&](std::size_t,const Composition& a,const Composition& b,bool){
      if(a.X[2]<=0 || b.X[2]<=0)throw std::domain_error("test: lost trace helium");
      return MetalCNFaceResponse{};
    };
    try {
      const auto result=burn_metal_cn_and_diffuse(uniform,uniform,nuclear,{{0,2},{2,3}},zero,1.,options);
      bool same=true;for(const auto& next:result.composition)same&=next.X==c.X;
      check(same,"uniform warm start preserves trace composition");
    }catch(const std::exception& e){std::printf("trace warm start: %s\n",e.what());check(false,"uniform trace warm start succeeds");}
  }
  // Constant counterflow has a known one-step solution. A nearly pure-H
  // cell must not force dozens of global Newton halvings when its dependent
  // helium remainder rounds just below zero in an otherwise valid trial.
  for(double h:{.99999999999457423,std::nextafter(1.,0.)})for(double rate:{.001,.01}) {
    auto trace=model;MetalCNVector core{},surface{};
    core[0]=.7;core[1]=.1;surface[0]=h;surface[1]=1-h-1e-18;
    trace.comp={metal_cn_composition(left,core),metal_cn_composition(left,core),
        metal_cn_composition(left,surface)};
    for(auto& y:trace.y){y.lnT=std::log(1e4);y.lnrho=0;}
    const auto weights=nodal_mass_weights(trace);
    const MetalCNFlux flux=[=](std::size_t face,const Composition& a,const Composition& b,bool) {
      if(a.X[2]<=0 || b.X[2]<=0)throw std::domain_error("test: positive reference helium required");
      MetalCNFaceResponse f;if(face==1){f.rate[0]=-rate;f.rate[1]=rate;}return f;
    };
    SpeciesTransportOptions options;options.seed_present_species=true;options.abundance_tolerance=1e-12;
    try {
      const auto result=burn_metal_cn_and_diffuse(trace,trace,nuclear,{{0,1},{1,2},{2,3}},flux,1.,options);
      check(result.iterations<=2,"trace helium must not damp a linear counterflow solve",result.iterations);
      double error=0;
      for(std::size_t i=0;i<trace.size();++i) {
        auto exact=metal_cn_abundances(trace.comp[i]);
        const double exchange=i==0?0:(i==1?rate:-rate)/weights[i];
        exact[0]+=exchange;exact[1]-=exchange;
        const auto actual=metal_cn_abundances(result.composition[i]);
        for(std::size_t k=0;k<METAL_CN_SIZE;++k)error=std::max(error,std::abs(actual[k]-exact[k]));
        check(result.composition[i].X[2]>0,"counterflow retains admissible helium");
      }
      check(error<2e-15,"counterflow agrees with its conservative analytic solution",error);
      for(double b:result.integrated_balance)check(std::abs(b)<2e-15,"counterflow conserves each inventory",b);
      const MetalCNFlux zero=[](std::size_t,const Composition&,const Composition&,bool){return MetalCNFaceResponse{};};
      const auto steady=burn_metal_cn_and_diffuse(trace,trace,nuclear,{{0,1},{1,2},{2,3}},zero,1.,options);
      check(steady.composition.back().X==trace.comp.back().X,
          "an already converged trace-helium state is unchanged, with no abundance floor");
    }catch(const std::exception& e){std::printf("trace counterflow: %s\n",e.what());check(false,"trace counterflow succeeds");}
  }
  // Steep gradients in vanishing metals make the chemical-potential
  // derivative large even though the actual mass flux is negligible.
  // Keep every trace species, including its isotope ratios, without a floor.
  {
    auto trace=model;
    for(std::size_t i=0;i<trace.size();++i) {
      auto v=metal_cn_abundances(left);const double z=i==1?1e-48:1e-30;
      double old_z=0;for(std::size_t k=2;k<6;++k)old_z+=v[k];
      for(std::size_t k=2;k<6;++k)v[k]*=z/old_z;
      v[0]=.99;v[1]=1e-4;trace.comp[i]=metal_cn_composition(left,v);
      trace.y[i].lnT=std::log(1e4);trace.y[i].lnrho=0;
    }
    const MetalCNFlux flux=[](std::size_t,const Composition& a,const Composition& b,bool derivatives) {
      const double za=a.Z(),zb=b.Z(),gradient=std::log(za/zb),mean=.5*(za+zb);
      MetalSpeciesFaceResponse f;f.rate[2]=mean*gradient;f.rate[0]=-f.rate[2];
      f.dleft[2][2]=.5*gradient+mean/za;f.dright[2][2]=.5*gradient-mean/zb;
      f.dleft[0][2]=-f.dleft[2][2];f.dright[0][2]=-f.dright[2][2];
      return common_metal_cn_flux(f,a,b,derivatives);
    };
    try {
      const auto result=burn_metal_cn_and_diffuse(trace,trace,nuclear,{{0,1},{1,2},{2,3}},flux,1.);
      for(std::size_t i=0;i<trace.size();++i) {
        const auto x=metal_cn_abundances(result.composition[i]);
        for(std::size_t k=2;k<6;++k)check(x[k]>0 && x[k]<1e-28,"trace metals retained without a floor");
      }
      for(double b:result.integrated_balance)check(std::abs(b)<1e-14,"trace chemical-potential flux conserves material",b);
    } catch(const std::exception& e) {std::printf("trace gradient: %s\n",e.what());check(false,"extreme trace-metal gradient has a nonsingular solve");}
  }
  // Resolve the allowed error against emitted energy while retaining
  // independent fuel, source and thermal-equation requirements.
  {
    auto cold=model;for(auto& y:cold.y){y.lnT=std::log(1e4);y.lnrho=std::log(1e-8);y.L=1e14;}
    EvolutionStep step;step.converged=true;step.model=cold;
    auto v=metal_cn_abundances(cold.comp[1]);v[0]+=1e-14;
    step.model.comp[1]=metal_cn_composition(cold.comp[1],v);
    auto audit=driver::check_interval(cold,step,1.,nuclear,1e-14);
    check(std::abs(audit.mass_error_surface)>10*audit.mass_roundoff_surface,
          "energy fixture resolves the error above storage rounding",audit.mass_error_surface);
    check(std::abs(audit.mass_error_surface)<1e-8 && audit.pass,
          "declared binding energy budget permits a bounded numerical residual",audit.mass_error_surface);
    v=metal_cn_abundances(cold.comp[1]);v[0]+=5e-14;
    step.model.comp[1]=metal_cn_composition(cold.comp[1],v);
    audit=driver::check_interval(cold,step,1.,nuclear,1e-12);
    check(!audit.pass && std::abs(audit.mass_error_surface)>1e-8,
          "binding energy above the declared budget is rejected",audit.mass_error_surface);
    check(driver::check_interval(cold,step,1.,nuclear,1e-12,2e-7,1e-6).pass,
          "explicit one-ppm energy budget admits the bounded residual");
    v=metal_cn_abundances(cold.comp[1]);v[0]+=5e-11;
    step.model.comp[1]=metal_cn_composition(cold.comp[1],v);
    const auto over_budget=driver::check_interval(cold,step,1.,nuclear,1e-9,2e-7,1e-6);
    check(!over_budget.pass && std::abs(over_budget.mass_error_surface)>1e-6,
          "one-ppm budget still rejects excess binding energy",over_budget.mass_error_surface);
    for(double invalid:{0.,-1.,.002,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
      check(rejects([&]{driver::check_interval(cold,step,1.,nuclear,1e-12,2e-7,invalid);}),
            "invalid inventory energy budgets are rejected");
    v=metal_cn_abundances(cold.comp[1]);v[0]+=5e-14;
    step.model.comp[1]=metal_cn_composition(cold.comp[1],v);
    for(auto& y:cold.y)y.L=1e16;for(auto& y:step.model.y)y.L=1e16;
    audit=driver::check_interval(cold,step,1.,nuclear,1e-14);
    check(!audit.pass && audit.maximum_species_error>1e-14,
          "fuel inventory is independent of the energy allowance",audit.maximum_species_error);
    check(!driver::check_interval(cold,step,1.,nuclear,1e-14,2e-7,1e-6).pass,
          "one-ppm binding budget retains the fuel inventory requirement");
    step.model=cold;step.luminosity_balance=1e-6;
    check(!driver::check_interval(cold,step,1.,nuclear,1e-14).pass,
          "first-law requirement retains its original limit");
    check(driver::check_interval(cold,step,1.,nuclear,1e-12,2e-5).pass,
          "declared thermal allowance permits a bounded residual");
    for(double invalid:{0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
      check(rejects([&]{driver::check_interval(cold,step,1.,nuclear,1e-12,invalid);}),
            "invalid thermal allowance cannot disable the energy audit");
    step.luminosity_balance=3e-5;
    check(!driver::check_interval(cold,step,1.,nuclear,1e-12,2e-5).pass,
          "thermal error above its selected allowance is rejected");
    check(!driver::check_interval(cold,step,1.,nuclear,1e-12,2e-5,1e-6).pass,
          "one-ppm binding budget retains the thermal requirement");
    step.luminosity_balance=0;
    auto excess=metal_cn_abundances(cold.comp[1]);excess[0]+=5e-12;
    step.model.comp[1]=metal_cn_composition(cold.comp[1],excess);
    const auto failed_binding=driver::check_interval(cold,step,1.,nuclear,1e-12,2e-5);
    check(!failed_binding.pass && std::abs(failed_binding.mass_error_surface)>1e-8,
          "thermal allowance does not weaken nuclear binding conservation");
    step.model=cold;
    step.luminosity_balance=0;step.nuclear_luminosity=1e-6*cold.y.back().L;
    check(!driver::check_interval(cold,step,1.,nuclear,1e-12,2e-5).pass,
          "thermal allowance does not weaken source consistency");
    check(!driver::check_interval(cold,step,1.,nuclear,1e-12,2e-5,1e-6).pass,
          "one-ppm binding budget retains nuclear source consistency");
    check(!driver::check_interval(cold,step,1.,nuclear,1e-14).pass,
          "source consistency retains its original limit");
  }
  {
    // One mixed region (a fully convective star): the integrated balance has a representable floor |E_kk| ulp(x_k),
    // since a smaller Newton correction rounds to zero. A target below that floor stalls without the floor and
    // converges with it; the balance actually returned stays at roundoff. Multi-region solves keep the strict target.
    auto warm=model;
    for(std::size_t i=0;i<3;++i){warm.y[i].lnT=std::log(1.2e7+1e6*static_cast<double>(i));warm.y[i].lnrho=std::log(300.);}
    const double dt=1e13;const std::vector<double> none(2,0.);
    const MetalCNFlux flux=[&](std::size_t,const Composition& a,const Composition& b,bool derivatives) {
      return common_metal_cn_flux(material_flux(a,b,1/dt),a,b,derivatives);
    };
    SpeciesTransportOptions strict;strict.abundance_tolerance=1e-14;strict.integrated_balance_tolerance=1e-19;
    strict.single_region_balance_floor=false;
    std::string stalled;
    try{burn_metal_cn_and_diffuse(warm,warm,nuclear,{{0,3}},flux,dt,strict,none);}
    catch(const std::runtime_error& e){stalled=e.what();}
    check(!stalled.empty(),"single region: a balance target below the representable floor stalls without the floor");
    auto floored=strict;floored.single_region_balance_floor=true;
    try {
      const auto r=burn_metal_cn_and_diffuse(warm,warm,nuclear,{{0,3}},flux,dt,floored,none);
      double worst=0;for(double x:r.integrated_balance)worst=std::max(worst,std::abs(x));
      check(worst<=1e-14,"single region: floor converges with the balance at roundoff",worst);
      check(worst>floored.integrated_balance_tolerance,"single region control exercises the floor",worst);
      std::printf("  single-region floor: stalled without (%s); converged with balance %.3g in %zu iterations\n",
                  stalled.substr(0,60).c_str(),worst,r.iterations);
    }catch(const std::exception& e){check(false,"single region: floor converges");std::printf("  %s\n",e.what());}
    // A multi-region solve is unchanged by the option: the same unrepresentable target still fails.
    check(rejects([&]{burn_metal_cn_and_diffuse(warm,warm,nuclear,{{0,2},{2,3}},flux,dt,floored,none);}),
          "multi-region solves keep the strict balance target");
  }
  const auto path=std::filesystem::temp_directory_path()/"ember-metal-cn-checkpoint-test.restart";
  check(!std::filesystem::exists(path),"checkpoint test uses a new file");
  driver::Checkpoint state{model,1.,1,0};driver::Selections selections{"metal-cn","a","b","c","d"};driver::Identities identities{{"executable","test-only"}};
  driver::write_checkpoint(path,state,selections,1.,identities);
  const auto restored=driver::read_checkpoint(path,3,model.M,model.comp.front(),selections,1.,identities);
  check(restored.model.comp==model.comp,"variable-metal physical checkpoint round trip");
  check(rejects([&]{driver::read_checkpoint(path,3,model.M,old,selections,1.,identities);}),"physical checkpoint rejects proxy convention");
  std::filesystem::remove(path);
  check(rejects([&]{burn_cn_and_diffuse(model,model,nuclear,{{0,3}},[](auto,const auto&,const auto&,bool){return CNSpeciesFaceResponse{};},1.);}),"old solver rejects physical metal convention");
  std::printf("%d checks, %d failures; flux %.4g source %.4g balance %.4g mass-energy %.4g extreme-mixing-local-mismatch %.4g\n",checks,failures,max_flux,max_source,max_balance,max_energy,max_stiff_mismatch);
  return failures?1:0;
}

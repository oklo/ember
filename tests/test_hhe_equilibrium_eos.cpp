#include "ember/eos_hhe_equilibrium.hpp"
#include "ember/detail/ion_ocp_components.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* message) {
  if(!ok) {++failures;std::cerr<<message<<'\n';}
}
class Reference final : public MaterialEos {
 public:
  explicit Reference(ColdHeliumOptions options, bool table_pattern=false,
                     bool check_density_anchor=false, bool missing_mixed_face=false)
      :options_(options),table_pattern_(table_pattern),check_density_anchor_(check_density_anchor),
       missing_mixed_face_(missing_mixed_face) {}
  const char* name() const override {return "unmatched cold test reference";}
  std::array<HelmholtzJet,10> material_jets(double T,double rho,const Composition& c,
                                          std::size_t n) const override {
    if(c.inert_group_shares && (*c.inert_group_shares)[0]<0)
      throw std::domain_error("test material: invalid metal-group share");
    if(missing_mixed_face_ && ((rho>1400 && rho<1500 && c.X[0]>.3)
        || (rho>1200 && rho<1300 && c.X[0]>.5)
        || (rho>1100 && rho<1150 && c.X[0]>.7)))
      throw std::domain_error("test material: unsupported old mixed-face phase");
    if(table_pattern_) {
      const auto pattern=solar_scaled(0.,1.);
      for(std::size_t k=METAL_BEGIN;k<METAL_END;++k)
        if(c.Z()>0 && std::abs(c.X[k]/c.Z()-pattern.X[k])>1e-12)
          throw std::domain_error("test material: changed relative metal pattern");
    }
    return cold_helium_material_jets(T,rho,c,n,options_);
  }
  void validate_composition_domain(double T,double rho,const Composition& c) const override {
    cold_helium_validate(T,rho,c,options_);
  }
  std::optional<DensityRange> density_range_near(double T,const Composition& c,double) const override {
    if(!check_density_anchor_)return {};
    // The table-backed provider checks this anchor while joining its cold
    // density intervals. It need not be the density being inverted.
    cold_helium_validate(T,3000.,c,options_);
    return DensityRange{1500.,5000.};
  }
 private:
  ColdHeliumOptions options_;
  bool table_pattern_;
  bool check_density_anchor_;
  bool missing_mixed_face_;
};
}
int main()try {
  ColdHeliumOptions options;
  options.mixture_phase=true;options.deep_solid=true;
  options.liquid_continuation_gamma=200;
  options.reduced_hydrogen_anharmonic=true;options.nonlinear_hhe_mixing=true;
  auto liquid_options=options;
  liquid_options.mixture_phase=false;liquid_options.deep_solid=false;
  liquid_options.max_helium_gamma=250;
  liquid_options.phase_model_branch=true;
  Reference original(options),liquid(liquid_options);
  HHeEquilibriumEos eos(original,liquid,options);
  Composition c;c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
  c.X[0]=.012;c.X[1]=4e-7;c[Species::Zrest]=1e-50;c.X[2]=1-c.X[0]-c.X[1]-c.Z();
  // A 1e-4 perturbation resolves the equilibrium solver residual while
  // remaining well inside this broad coexistence interval.
  constexpr double rho=2240.,h=1e-4;
  bool liquid_seen=false,mixture_seen=false,solid_seen=false;
  for(double T:{59000.,52000.,45000.}) {
    const auto e=eos.eval_with_derivatives(T,rho,c);
    const auto plus=eos.eval(T*std::exp(h),rho,c),minus=eos.eval(T*std::exp(-h),rho,c);
    const auto f=eos.solid_response(T,rho,c);
    const auto fp=eos.solid_response(T*std::exp(h),rho,c),fm=eos.solid_response(T*std::exp(-h),rho,c);
    check(e.state.cv>0 && e.state.chiRho>0,"positive heat capacity and compressibility");
    check(f[0]>=0 && f[0]<=1,"physical solid fraction");
    const Eos& phase_provider=eos;
    check(phase_provider.solid_fraction(T,rho,c)==f[0],
          "fluid mixing queries the selected equilibrium phase");
    std::cout<<"Cv_fd_error="<<((plus.E-minus.E)/(2*h*T*e.state.cv)-1)<<" fraction_fd_error="<<((fp[0]-fm[0])/(2*h)-f[1])<<" fraction_T="<<f[1]<<'\n';
    check(std::abs((plus.E-minus.E)/(2*h*T*e.state.cv)-1)<2e-4,
          "latent heat agrees with energy derivative");
    check(std::abs((plus.P-minus.P)/(2*h*e.state.P*e.state.chiT)-1)<2e-4,
          "pressure thermal derivative");
    check(std::abs((fp[0]-fm[0])/(2*h)-f[1])<2e-4*std::max(1.,std::abs(f[1])),
          "mobility fraction has the same thermal response");
    liquid_seen|=f[0]==0;solid_seen|=f[0]==1;mixture_seen|=f[0]>0&&f[0]<1;
    // At Z=1e-50, averaging the two Maxwell routes can amplify roundoff
    // into an enormous H/metal cross derivative. Check against changes of
    // the metal chemical potential along the resolved hydrogen direction.
    // These two steps lie between phase-solve noise and curvature error.
    if(f[0]>0 && f[0]<1)for(double dx:{1e-5,3e-5}) {
      auto up=c,down=c;up.X[0]+=dx;up.X[2]-=dx;down.X[0]-=dx;down.X[2]+=dx;
      const auto potential=eos.composition_potential(T,rho,c);
      const double numerical=(eos.composition_potential(T,rho,up).gradient[2]
                             -eos.composition_potential(T,rho,down).gradient[2])/(2*dx);
      const double relative=std::abs(potential.hessian[0][2]-numerical)/std::max(1.,std::abs(numerical));
      check(relative<5e-4,"trace-metal cross derivative agrees with chemical-potential change");
    }
    const auto chemical=eos.isobaric_composition_response(T,rho,c,{true,false,false});
    check(chemical.potential_hessian[0][0]>0,"positive isobaric hydrogen curvature");
    for(std::size_t n:{1,4,10}) {
      const auto a=eos.material_jets(T,rho,c,n),b=eos.material_jets(T,rho,c,10);
      check(a[0]==b[0],"query order does not change the material potential");
    }
    std::cout<<"T="<<T<<" solid="<<f[0]<<" Cv="<<e.state.cv<<'\n';
  }
  auto trace=c;trace.X[0]=1e-7;trace.X[2]=1-trace.X[0]-trace.X[1]-trace.Z();
  const auto solid=eos.solid_response(55000,rho,trace);
  solid_seen|=solid[0]==1;
  check(liquid_seen&&mixture_seen&&solid_seen,"all three phase selections exercised");
  // A cached state must not conceal changed composition metadata from its
  // material provider, even when the bulk abundance array is unchanged.
  (void)eos.material_jets(59000.,rho,c,10);
  auto invalid_group=c;invalid_group.inert_group_shares=std::array<double,4>{-1.,2.,0.,0.};
  bool rejected_group=false;
  try {(void)eos.material_jets(59000.,rho,invalid_group,10);}
  catch(const std::domain_error&){rejected_group=true;}
  check(rejected_group,"phase cache must retain complete composition identity");
  // A table-backed phase evaluator requires its fixed metal pattern in
  // enriched comparison phases as well as in the bulk. Putting all trial
  // metals in Zrest creates an artificial limit at Z about 1.4e-12.
  Reference patterned_original(options,true),patterned_liquid(liquid_options,true);
  HHeEquilibriumEos patterned(patterned_original,patterned_liquid,options);
  auto enriched=solar_scaled(.012,1e-30);
  enriched.basis=AbundanceBasis::baryon_mass;enriched.metal_inventory=MetalInventory::gs98;
  enriched.X[1]=4e-7;enriched.X[2]=1-enriched.X[0]-enriched.X[1]-enriched.Z();
  for(double T:{59000.,52000.,45000.}) {
    const auto state=patterned.eval(T,rho,enriched);
    const auto fraction=patterned.solid_response(T,rho,enriched);
    check(state.cv>0&&state.chiRho>0,"fixed metal pattern is retained in phase queries");
    check(fraction[0]>=0&&fraction[0]<=1,"enriched phase fraction remains physical");
  }
  // Below Z~1e-154, differentiating log(Z) before multiplying by Z
  // overflows even though the required ideal-mixing Hessian is finite.
  // The trace-metal limit must retain the same bulk phase thermodynamics.
  for(double z:{1e-160,1e-200,1e-240,1e-260,1e-280,1e-290}) {
    auto tiny=solar_scaled(.012,z);tiny.basis=AbundanceBasis::baryon_mass;
    tiny.metal_inventory=MetalInventory::gs98;tiny.X[1]=4e-7;
    tiny.X[2]=1-tiny.X[0]-tiny.X[1]-tiny.Z();
    const auto state=patterned.eval(59000.,rho,tiny);
    const auto reference=patterned.eval(59000.,rho,enriched);
    check(std::isfinite(state.cv)&&state.cv>0,"finite heat capacity with extremely dilute metals");
    check(std::abs(state.cv/reference.cv-1)<1e-5 && std::abs(state.P/reference.P-1)<1e-8,
          "diluting irrelevant trace metals preserves bulk thermodynamics");
  }
  // Captured cooling-mantle state. The equilibrium search enriches its
  // liquid candidate above X=1e-6; both phase branches must admit that state.
  auto mantle=trace;mantle.X[0]=1.94e-7;mantle.X[1]=9.9e-8;
  mantle[Species::Zrest]=7.7e-29;mantle.X[2]=1-mantle.X[0]-mantle.X[1]-mantle.Z();
  for(double temperature:{53554.,53000.,50000.}) {
    const auto state=eos.eval(temperature,5983.3,mantle);
    check(state.cv>0&&state.chiRho>0,"trace-H phase branch remains supported as the mantle cools");
    const auto fraction=eos.solid_response(temperature,5983.3,mantle);
    check(fraction[0]>=0&&fraction[0]<=1,"bounded cold-mantle solid fraction");
  }
  // Captured H/He3 interface on the 338 K cooling model. The fixed-composition
  // solid soft minimum rejects a minute solid tail as this liquid cools.
  // Compare with the independently requested liquid reference, including heat
  // derivatives, rather than accepting an extrapolated solid contribution.
  {
    auto o=options;o.hydrogen_layer=true;o.dense_transition=true;
    o.max_mixture_hydrogen=1; // Analytic branch used inside the H-layer provider.
    o.maximum_hydrogen_quantum=6;o.phase_liquid_gamma=400;
    o.ultratrace_hydrogen=1e-4;o.bc22_proton_extension=true;
    o.trace_quantum_extension=true;o.warm_liquid_mixture_coupling=true;
    auto l=o;l.mixture_phase=false;l.deep_solid=false;
    l.max_helium_gamma=400;l.phase_model_branch=true;
    Reference old(o),liquid_layer(l);HHeEquilibriumEos selected(old,liquid_layer,o);
    auto interface=solar_scaled(.5165804563527648,8.164608702851131e-42);
    interface.basis=AbundanceBasis::baryon_mass;
    interface.metal_inventory=MetalInventory::gs98;
    interface.X[1]=.26588098814155;
    interface.X[2]=1-interface.X[0]-interface.X[1]-interface.Z();
    constexpr double density=1286.6056887257262;
    for(double T:{32329.195233582603,32000.,31000.,30000.}) {
      const auto state=selected.eval(T,density,interface);
      const auto reference=liquid_layer.eval(T,density,interface);
      check(selected.solid_response(T,density,interface)[0]==0,
            "H-rich liquid window suppresses unsupported solid correction");
      check(state.cv>0&&state.chiRho>0,"H-rich liquid is thermally and mechanically stable");
      check(std::abs(state.cv/reference.cv-1)<1e-8 &&
            std::abs(state.P/reference.P-1)<1e-10,
            "H-rich equilibrium agrees with liquid heat capacity and pressure");
      const auto plus=selected.eval(T*std::exp(h),density,interface);
      const auto minus=selected.eval(T*std::exp(-h),density,interface);
      check(std::abs((plus.E-minus.E)/(2*h*T*state.cv)-1)<2e-5,
            "H-rich liquid heat capacity agrees with its energy derivative");
      selected.validate_composition_domain(T,density,interface);
    }
    bool refused=false;
    try{selected.eval(20000.,density,interface);}catch(const std::domain_error&){refused=true;}
    check(refused,"H-rich phase extension retains quantum-fit limits");
  }
  // Conditional liquid support keeps every sampled solid through Xs=.2.
  // It must admit the supported warm state and refuse the colder state
  // once one of those same supported solids undercuts the liquid.
  {
    auto o=options;o.hydrogen_layer=true;o.dense_transition=true;
    o.max_mixture_hydrogen=1;o.maximum_hydrogen_quantum=6;
    o.phase_liquid_gamma=600;o.ultratrace_hydrogen=1e-4;
    o.bc22_proton_extension=true;o.trace_quantum_extension=true;
    o.crystal_quantum_extension=true;o.warm_liquid_mixture_coupling=true;
    o.proton_exchange_extension=true;o.interface_liquid_window=true;
    o.cold_trace_hydrogen=true;o.dilute_hydrogen_band=true;
    o.hhe_liquid_composition_extension=true;
    auto l=o;l.mixture_phase=false;l.deep_solid=false;
    l.max_helium_gamma=600;l.phase_model_branch=true;
    Reference old(o),liquid_phase(l);HHeEquilibriumEos selected(old,liquid_phase,o);
    auto interface=solar_scaled(.2161721,1.5e-29);
    interface.basis=AbundanceBasis::baryon_mass;interface.metal_inventory=MetalInventory::gs98;
    interface.X[1]=9.606297e-6;
    interface.X[2]=1-interface.X[0]-interface.X[1]-interface.Z();
    constexpr double T=28925.25,r=1756.475;
    const auto state=selected.eval(T,r,interface),liquid_state=liquid_phase.eval(T,r,interface);
    check(state.cv>0&&state.chiRho>0,"conditional mixed liquid is stable");
    check(std::abs(state.cv/liquid_state.cv-1)<1e-12 &&
          std::abs(state.P/liquid_state.P-1)<1e-12,
          "conditional liquid retains its reference potential");
    const auto up=selected.eval(T*std::exp(h),r,interface),dn=selected.eval(T*std::exp(-h),r,interface);
    check(std::abs((up.E-dn.E)/(2*h*T*state.cv)-1)<2e-5,
          "conditional liquid has consistent thermal derivatives");
    bool refused=false;
    try{selected.eval(.85*T,r,interface);}catch(const std::domain_error& e){
      refused=std::string(e.what()).find("supported solid within margin")!=std::string::npos;
    }
    check(refused,"conditional liquid refuses a lower supported solid");

    auto extended_options=o;extended_options.hhe_mixed_solid_extension=true;
    HHeEquilibriumEos freezing_eos(old,liquid_phase,extended_options);
    check(freezing_eos.solid_response(T,r,interface)[0]==0,
          "mixed-solid assessment retains the warm liquid");
    double cold=.80*T,warm=T,mid=0,fraction=0;
    check(freezing_eos.solid_response(cold,r,interface)[0]==1,
          "mixed-solid assessment reaches the colder solid");
    for(unsigned i=0;i<24;++i) {
      mid=.5*(cold+warm);fraction=freezing_eos.solid_response(mid,r,interface)[0];
      if(fraction>.2&&fraction<.8)break;
      if(fraction>=.8)cold=mid;else warm=mid;
    }
    check(fraction>.2&&fraction<.8,"mixed-solid assessment resolves coexistence");
    const auto mixture=freezing_eos.eval(mid,r,interface);
    check(mixture.cv>0&&mixture.chiRho>0,"mixed H/He coexistence is stable");
    // In this unmatched analytic reference, h=1e-6 amplifies the phase
    // solve's residual. Require agreement across three resolved steps;
    // no phase-solver acceptance tolerance is changed for this test.
    for(double probe:{1e-5,3e-5,1e-4}) {
      const auto a=freezing_eos.eval(mid*std::exp(probe),r,interface);
      const auto b=freezing_eos.eval(mid*std::exp(-probe),r,interface);
      std::cout<<"mixed-solid probe="<<probe<<" Cv_fd_error="<<((a.E-b.E)/(2*probe*mid*mixture.cv)-1)
               <<" P_fd_error="<<((a.P-b.P)/(2*probe*mixture.P*mixture.chiT)-1)<<'\n';
      check(std::abs((a.E-b.E)/(2*probe*mid*mixture.cv)-1)<2e-3,
            "mixed H/He latent heat equals the energy derivative");
      check(std::abs((a.P-b.P)/(2*probe*mixture.P*mixture.chiT)-1)<2e-3,
            "mixed H/He coexistence pressure derivative");
    }
    // The actual mixed face lies below the former full-weight density1500.
    // Model the original reference's unavailable phase independently from
    // the equilibrium reference; the unused original must not be queried.
    auto rich_face=solar_scaled(.3938206405,2.002794e-31);
    rich_face.basis=AbundanceBasis::baryon_mass;rich_face.metal_inventory=MetalInventory::gs98;
    rich_face.X[1]=.1589027487;rich_face.X[2]=1-rich_face.X[0]-rich_face.X[1]-rich_face.Z();
    constexpr double face_density=1469.661294;
    Reference limited_old(o,false,false,true);
    HHeEquilibriumEos face_eos(limited_old,liquid_phase,extended_options);
    for(double face_T:{40000.,35000.}) {
      const auto face_state=face_eos.eval(face_T,face_density,rich_face);
      check(face_state.cv>0&&face_state.chiRho>0,"mixed face has supported material response below density1500");
      const auto a=face_eos.eval(face_T*std::exp(h),face_density,rich_face);
      const auto b=face_eos.eval(face_T*std::exp(-h),face_density,rich_face);
      check(std::abs((a.E-b.E)/(2*h*face_T*face_state.cv)-1)<5e-4,
            "mixed face retains consistent thermal response");
    }
    // The colder sequence also occupies a hydrogen/He3-rich cell at rho1229.
    // Its equilibrium liquid is supported while the unused old phase is not.
    auto rich_cell=rich_face;rich_cell.X[0]=.56987490838;rich_cell.X[1]=.32485599957;
    rich_cell.X[2]=1-rich_cell.X[0]-rich_cell.X[1]-rich_cell.Z();
    for(double cell_T:{35000.,30000.}) {
      const auto state=face_eos.eval(cell_T,1229.034519,rich_cell);
      check(state.cv>0&&state.chiRho>0,"mixed cell has supported material response at density1229");
      const auto a=face_eos.eval(cell_T*std::exp(h),1229.034519,rich_cell);
      const auto b=face_eos.eval(cell_T*std::exp(-h),1229.034519,rich_cell);
      check(std::abs((a.E-b.E)/(2*h*cell_T*state.cv)-1)<5e-4,
            "colder mixed cell retains consistent thermal response");
    }
    // The next mixed face is at rho=1107. Its original fixed-composition
    // phase is unavailable while the equilibrium liquid is still supported.
    // Full equilibrium weight must avoid querying that unused reference.
    auto cold_face=rich_face;cold_face.X[0]=.77707838133;cold_face.X[1]=.17708652175;
    cold_face.X[2]=1-cold_face.X[0]-cold_face.X[1]-cold_face.Z();
    auto shared_options=extended_options;shared_options.hhe_proton_polarization=ProtonPolarization::shared_liquid;
    HHeEquilibriumEos cold_face_eos(limited_old,liquid_phase,shared_options);
    for(double face_T:{30000.,25000.}) {
      const auto state=cold_face_eos.eval(face_T,1106.684, cold_face);
      check(state.cv>0&&state.chiRho>0,"colder mixed face has a supported equilibrium reference");
      const auto a=cold_face_eos.eval(face_T*std::exp(h),1106.684,cold_face);
      const auto b=cold_face_eos.eval(face_T*std::exp(-h),1106.684,cold_face);
      check(std::abs((a.E-b.E)/(2*h*face_T*state.cv)-1)<5e-4,
            "colder mixed face retains its energy derivative");
    }
    // This unmatched analytic reference favours a solid sooner than the
    // actual source-aligned material. Preserve that refusal, rather than
    // using the density change to override a lower competing phase.
    refused=false;
    try{face_eos.eval(20000.,face_density,rich_face);}catch(const std::domain_error& e){
      refused=std::string(e.what()).find("supported solid within margin")!=std::string::npos;
    }
    check(refused,"mixed-face coverage still refuses a lower supported solid");
    auto invalid=extended_options;invalid.hhe_liquid_composition_extension=false;
    refused=false;
    try{HHeEquilibriumEos bad(old,liquid_phase,invalid);}catch(const std::invalid_argument&){refused=true;}
    check(refused,"mixed-solid extension requires its liquid reference coverage");
    invalid=extended_options;invalid.hhe_mixed_solid_extension=false;
    invalid.hhe_proton_polarization=ProtonPolarization::shared_liquid;refused=false;
    try{HHeEquilibriumEos bad(old,liquid_phase,invalid);}catch(const std::invalid_argument&){refused=true;}
    check(refused,"common proton polarization requires explicit mixed-solid coverage");
  }
  // Deep trace solid: the optional approximation bypasses hypothetical
  // enriched-liquid queries, while retaining a differentiated potential.
  {
    auto o=options;o.phase_liquid_gamma=600;o.ultratrace_hydrogen=1e-4;
    o.bc22_proton_extension=true;o.trace_quantum_extension=true;
    o.crystal_quantum_extension=true;o.cold_trace_hydrogen=true;
    o.dilute_hydrogen_band=true;o.proton_exchange_extension=true;
    auto l=o;l.mixture_phase=false;l.deep_solid=false;
    l.max_helium_gamma=600;l.phase_model_branch=true;
    Reference old(o),liquid_phase(l);
    HHeEquilibriumEos baseline(old,liquid_phase,o);
    o.hhe_trace_solid=true;HHeEquilibriumEos selected(old,liquid_phase,o);
    for(double impurity:{1e-6,3e-6,6e-6}) {
      auto dilute=solar_scaled(1e-7,1e-20);
      dilute.basis=AbundanceBasis::baryon_mass;dilute.metal_inventory=MetalInventory::gs98;
      dilute.X[1]=impurity-1e-7;dilute.X[2]=1-dilute.X[0]-dilute.X[1]-dilute.Z();
      constexpr double density=5500;
      const double gammaT=detail::ioffe::plasma(0.,std::log(density*dilute.mu_elec_inv()/constants::amu),4.,2.).gami;
      for(double gamma:{290.,310.,325.,340.,355.,390.,440.,460.}) {
        const double T=gammaT/gamma;
        const auto state=selected.eval(T,density,dilute);
        const auto a=selected.eval(T*std::exp(h),density,dilute);
        const auto b=selected.eval(T*std::exp(-h),density,dilute);
        check(state.cv>0&&state.chiRho>0,"dilute-solid join retains stable thermal and pressure responses");
        check(std::abs((a.E-b.E)/(2*h*T*state.cv)-1)<5e-4,
              "dilute-solid thermal join includes its energy derivatives");
        check(std::abs((a.P-b.P)/(2*h*state.P*state.chiT)-1)<5e-4,
              "dilute-solid thermal join includes its pressure derivatives");
        if(gamma<300 || impurity>5e-6)
          check(selected.material_jets(T,density,dilute,10)==baseline.material_jets(T,density,dilute,10),
                "dilute approximation leaves warmer and non-dilute material unchanged");
        if(gamma>350 && impurity<2e-6)
          check(selected.material_jets(T,density,dilute,10)==old.material_jets(T,density,dilute,10),
                "deep dilute material retains the existing solid potential");
        if(impurity==3e-6 && gamma==325.) {
          constexpr double dx=1e-9;
          auto plus=dilute,minus=dilute;plus.X[0]+=dx;plus.X[2]-=dx;minus.X[0]-=dx;minus.X[2]+=dx;
          const auto chemical=selected.composition_potential(T,density,dilute);
          const double numerical=(selected.composition_potential(T,density,plus).gradient[0]
                                 -selected.composition_potential(T,density,minus).gradient[0])/(2*dx);
          check(std::abs(chemical.hessian[0][0]/numerical-1)<5e-4,
                "dilute-solid composition join includes chemical derivatives");
        }
      }
      if(impurity<2e-6) {
        const double T=gammaT/650.;
        const auto state=selected.eval(T,density,dilute);
        check(state.cv>0&&state.chiRho>0&&selected.solid_response(T,density,dilute)[0]==1,
              "dilute solid continues without an unsupported supercooled liquid");
      }
    }
    auto invalid=o;invalid.deep_solid=false;bool refused=false;
    try{HHeEquilibriumEos bad(old,liquid_phase,invalid);}catch(const std::invalid_argument&){refused=true;}
    check(refused,"trace approximation requires a deep-solid reference");
  }
  // Near-pure helium crossing crystallization inside the density overlap.
  // A narrow blend of two individually stable potentials can give a negative
  // thermal-pressure response through the derivative of its density weight.
  {
    auto o=options;o.phase_liquid_gamma=400;o.ultratrace_hydrogen=1e-4;
    o.bc22_proton_extension=true;o.trace_quantum_extension=true;
    o.crystal_quantum_extension=true;
    auto l=o;l.mixture_phase=false;l.deep_solid=false;
    l.max_helium_gamma=400;l.phase_model_branch=true;
    Reference old(o),liquid_phase(l);HHeEquilibriumEos selected(old,liquid_phase,o);
    auto freezing=solar_scaled(8.3387054241876848e-7,4.7231616739109535e-23);
    freezing.basis=AbundanceBasis::baryon_mass;freezing.metal_inventory=MetalInventory::gs98;
    freezing.X[1]=3.2670890748879714e-7;
    freezing.X[2]=1-freezing.X[0]-freezing.X[1]-freezing.Z();
    unsigned supported=0;
    for(double T:{74100.,74000.,73900.,73800.,73700.})try {
      const auto v=selected.eval(T,5761.77946826698,freezing);
      check(v.cv>0&&v.chiRho>0&&v.chiT>0,"positive response through phase-density overlap");
      ++supported;
    }catch(const std::domain_error&){}
    check(supported==5,"phase-density overlap admits the cooling-mantle states");
  }
  // A captured 326 K envelope state is supported by phase equilibrium, but
  // the unused same-composition phase treatment rejects a bracket anchor.
  // Recover a known pressure to check the actual path through the EOS API.
  {
    auto o=options;o.hydrogen_layer=true;o.dense_transition=true;
    o.max_mixture_hydrogen=1;o.maximum_hydrogen_quantum=6;
    o.phase_liquid_gamma=600;o.ultratrace_hydrogen=1e-4;
    o.bc22_proton_extension=true;o.trace_quantum_extension=true;
    o.crystal_quantum_extension=true;o.warm_liquid_mixture_coupling=true;
    o.proton_exchange_extension=true;o.interface_liquid_window=true;
    auto l=o;l.mixture_phase=false;l.deep_solid=false;
    l.max_helium_gamma=600;l.phase_model_branch=true;
    Reference old(o,false,true),liquid_phase(l,false,true);
    HHeEquilibriumEos selected(old,liquid_phase,o);
    auto interface=solar_scaled(.04464098,8.657765e-121);
    interface.basis=AbundanceBasis::baryon_mass;interface.metal_inventory=MetalInventory::gs98;
    interface.X[1]=9.289117e-10;
    interface.X[2]=1-interface.X[0]-interface.X[1]-interface.Z();
    constexpr double T=30366.64,r=2114.;
    bool old_refused=false;
    try{old.density_range_near(T,interface,r);}catch(const std::domain_error&){old_refused=true;}
    check(old_refused,"captured unused phase branch refuses the density anchor");
    const auto state=selected.eval(T,r,interface);
    const auto recovered=selected.rho_from_PT(T,state.P,interface,r);
    check(std::abs(recovered/r-1)<1e-9,"active equilibrium reference supports local pressure inversion");
    auto overlap=interface;overlap.X[0]=.175;overlap.X[2]=1-overlap.X[0]-overlap.X[1]-overlap.Z();
    bool overlap_refused=false;
    try{selected.density_range_near(T,overlap,r);}catch(const std::domain_error&){overlap_refused=true;}
    check(overlap_refused,"density overlap retains the original phase bounds");
    bool cold_refused=false;
    try{selected.rho_from_PT(1000.,state.P,interface,r);}catch(const std::domain_error&){cold_refused=true;}
    check(cold_refused,"active equilibrium reference still enforces its own cold domain");
  }
  // Outside the assessed envelope, selecting this option must leave the
  // original reference untouched, including its existing core phase model.
  check(eos.material_jets(2e5,1e4,c,10)==original.material_jets(2e5,1e4,c,10),
        "original material outside envelope domain");
  check(eos.solid_response(2e5,1e4,c)==cold_helium_solid_response(2e5,1e4,c,options),
        "original solid response outside envelope domain");
  try {eos.material_jets(52000,rho,c,3);check(false,"invalid channel count refused");}
  catch(const std::invalid_argument&) {}
  for(unsigned k=0;k<4;++k) {
    auto bad=options;
    if(k==0)bad.mixture_phase=false;
    if(k==1)bad.nonlinear_hhe_mixing=false;
    if(k==2)bad.reduced_hydrogen_anharmonic=false;
    if(k==3)bad.liquid_continuation_gamma=0;
    try {HHeEquilibriumEos rejected(original,liquid,bad);check(false,"incompatible phase reference refused");}
    catch(const std::invalid_argument&) {}
  }
  std::cout<<"H/He equilibrium EOS failures "<<failures<<'\n';
  return failures?1:0;
}catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}

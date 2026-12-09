#include "ember/v2_from_chars.hpp"
#include "ember/ion_phase.hpp"
#include "ember/separated_ion_phase.hpp"
#include <any>
#include <memory>
#include "ember/eos_hhe_equilibrium.hpp"
#include "ember/radioactive_heating.hpp"
#include "ember/eos_variable_metal.hpp"
#include "lifetime_driver.hpp"
#include "envelope_reservoir.hpp"
#include "lifetime_extrapolation.hpp"
#include "ember/convection.hpp"
#include "ember/contracting_seed.hpp"
#include "ember/convective_evolution_checks.hpp"
#include "ember/convective_material_heat.hpp"
#include "ember/envelope_transport.hpp"
#include "ember/envelope_atmosphere.hpp"
#include "ember/envelope_gibbs.hpp"
#include "ember/evolution_checkpoint.hpp"
#include "ember/lithium.hpp"
#include "ember/deuterium.hpp"
#include "ember/runtime_identity.hpp"
#include "ember/atmosphere_deuterium.hpp"
#include "ember/atmosphere_pressure_matched.hpp"
#include "ember/atmosphere_pressure_overlap.hpp"
#include "ember/atmosphere_fixed_metal.hpp"
#include "ember/atmosphere_overlap.hpp"
#include "ember/atmosphere_metal_chain.hpp"
#include "ember/atmosphere_metal_interval.hpp"
#include "ember/atmosphere_hydrogen_interval.hpp"
#include "ember/atmosphere_hydrogen_envelope.hpp"
#include "ember/atmosphere_grid.hpp"
#include "ember/atmosphere_v2_edge.hpp"
#include "ember/conduction_table.hpp"
#include "ember/conduction_molecular.hpp"
#include "ember/conduction_cool.hpp"
#include "ember/eos_deuterium.hpp"
#include "ember/metal_microscopic_transport.hpp"
#include "ember/fingering_transport.hpp"
#include "ember/opacity_radiative.hpp"
#include "ember/opacity_conductive_interior.hpp"
#include "ember/opacity_plasma_cutoff.hpp"
#include <charconv>
#include <chrono>
#include <ctime>
#include <cstdlib>
#include "ember/detail/thermal_coordinate.hpp"
#include "ember/metal_group_sidecar.hpp"
#include "ember/metal_group_potential.hpp"
#include <iostream>
#include <set>

namespace ember::driver {
namespace {
constexpr double year=31557600.;
struct Settings {
  std::map<std::string,std::string> values;
  explicit Settings(const fs::path& path) {
    std::ifstream in(path);std::string line;
    if(!in)throw std::invalid_argument("missing lifetime configuration");
    while(std::getline(in,line)) {
      if(line.empty() || line.front()=='#')continue;
      std::istringstream row(line);std::string key,value,extra;
      if(!(row>>key>>std::quoted(value)) || row>>extra || !values.emplace(key,value).second)
        throw std::invalid_argument("invalid or duplicate lifetime setting: "+line);
    }
  }
  std::string get(const std::string& key) {
    auto found=values.find(key);if(found==values.end())throw std::invalid_argument("missing lifetime setting: "+key);
    auto value=found->second;values.erase(found);return value;
  }
  double number(const std::string& key) {
    const auto text=get(key);double x{};auto r=ember::v2::from_chars(text.data(),text.data()+text.size(),x);
    if(r.ec!=std::errc{} || r.ptr!=text.data()+text.size() || !std::isfinite(x))
      throw std::invalid_argument("invalid numeric lifetime setting: "+key);
    return x;
  }
};
double positive(const char* text) {
  std::string s(text);double x{};auto r=ember::v2::from_chars(s.data(),s.data()+s.size(),x);
  if(r.ec!=std::errc{} || r.ptr!=s.data()+s.size() || !std::isfinite(x) || x<=0)
    throw std::invalid_argument("positive finite lifetime argument required");
  return x;
}
bool has_D(const Model& m) {return std::any_of(m.comp.begin(),m.comp.end(),[](const auto& c){return c[Species::H2]!=0;});}
}

int lifetime_main(int argc,char** argv) {
  if(argc<5) {
    std::cerr<<"usage: ember-evolve --lifetime CONFIG TARGET_YEARS NEW_OUTPUT_DIRECTORY"
      " [--restart CHECKPOINT] [--restart-step-years Y] [--max-steps N] [--cpu-seconds S]\n"
      "Common Hayashi-to-remnant driver under integration. Source-domain failures stop; no atmosphere fallback.\n";
    return 2;
  }
  try {
    const auto wall_start=std::chrono::steady_clock::now();const auto cpu_start=std::clock();
    const fs::path config=fs::canonical(argv[2]),work=argv[4];const double target=positive(argv[3])*year;
    if(fs::exists(work))throw std::invalid_argument("lifetime output directory already exists");
    std::string restart;std::size_t maximum_steps=500;double maximum_cpu=240,restart_step_years=0;
    for(int i=5;i<argc;i+=2) {
      if(i+1>=argc)throw std::invalid_argument("lifetime option needs a value");
      const std::string key=argv[i];
      if(key=="--restart" && restart.empty())restart=argv[i+1];
      else if(key=="--restart-step-years" && restart_step_years==0)restart_step_years=positive(argv[i+1]);
      else if(key=="--max-steps") {
        const double value=positive(argv[i+1]);if(value>100000 || std::floor(value)!=value)throw std::invalid_argument("invalid step budget");
        maximum_steps=static_cast<std::size_t>(value);
      }else if(key=="--cpu-seconds")maximum_cpu=positive(argv[i+1]);
      else throw std::invalid_argument("unknown lifetime argument: "+key);
    }
    if(restart_step_years>0 && restart.empty())
      throw std::invalid_argument("--restart-step-years requires --restart");
    Settings cfg(config);
    if(cfg.get("version")!="1")throw std::invalid_argument("unsupported lifetime configuration version");
    const auto path=[&](const char* key){return fs::canonical(config.parent_path()/cfg.get(key));};
    const auto eos_path=path("eos"),low_path=path("opacity_low"),warm_path=path("opacity_warm"),bridge_path=path("opacity_bridge"),hot_path=path("opacity_hot");
    const auto helium_isotopes=cfg.values.contains("eos_helium_isotopes")?cfg.get("eos_helium_isotopes"):"tabulated";
    if(helium_isotopes!="tabulated" && helium_isotopes!="number_density")
      throw std::invalid_argument("unknown helium-isotope EOS interpolation");
    const auto composition_slopes=cfg.values.contains("eos_composition_slopes")?cfg.get("eos_composition_slopes"):"spline";
    if(composition_slopes!="spline" && composition_slopes!="local_helium_side")
      throw std::invalid_argument("unknown hydrogen-share composition slope rule");
    const auto low_metal_interpolation=cfg.values.contains("eos_low_metal_interpolation")
        ?cfg.get("eos_low_metal_interpolation"):"cubic";
    if(low_metal_interpolation!="cubic" && low_metal_interpolation!="quadratic"
        && low_metal_interpolation!="quadratic_local")
      throw std::invalid_argument("unknown low-metal EOS interpolation");
    const auto ion_quantum=cfg.values.contains("eos_ion_quantum")?cfg.get("eos_ion_quantum"):"none";
    if(ion_quantum!="none" && ion_quantum!="liquid_bc22")
      throw std::invalid_argument("unknown quantum-ion EOS selection");
    // Optional cold dense-He mixture, with a separately selected same-composition phase model.
    const auto cold_helium=cfg.values.contains("eos_cold_helium")?cfg.get("eos_cold_helium"):"none";
    if(cold_helium!="none" && cold_helium!="liquid_mixture" && cold_helium!="mixture_softmin")
      throw std::invalid_argument("unknown cold helium EOS selection");
    std::optional<ColdHeliumOptions> cold_helium_options;
    if(cold_helium!="none") {
      if(ion_quantum!="liquid_bc22")throw std::invalid_argument("eos_cold_helium requires eos_ion_quantum liquid_bc22");
      cold_helium_options=ColdHeliumOptions{};
      cold_helium_options->mixture_phase=cold_helium=="mixture_softmin";
      // Helium-coupling cut below which the mixture has no solid branch (default 90). Metal-group feedback
      // raises the freezing point ~2-3% at enriched shares, so the existing negligible-solid guard at the cut needs a
      // lower cut (85 measured invisible for the fixed pattern: <=2e-9 in P, E, cv). Recorded in the identity.
      if(cfg.values.contains("eos_minimum_solid_gamma")) {
        cold_helium_options->minimum_solid_gamma=cfg.number("eos_minimum_solid_gamma");
        if(!(cold_helium_options->minimum_solid_gamma>=60 && cold_helium_options->minimum_solid_gamma<=90))
          throw std::invalid_argument("eos_minimum_solid_gamma must lie in [60,90]");
      }
      cold_helium_options->liquid_continuation_gamma=(cfg.values.contains("eos_metal_liquid_continuation_gamma")?cfg.number("eos_metal_liquid_continuation_gamma"):0.);
      const double g=cold_helium_options->liquid_continuation_gamma;
      if(!(g==0. || (std::isfinite(g) && g>=175. && g<=300.)))
        throw std::invalid_argument("eos_metal_liquid_continuation_gamma must be zero or between 175 and 300");
      const auto transition=cfg.values.contains("eos_dense_hhe_transition")?cfg.get("eos_dense_hhe_transition"):"none";
      if(transition!="none"&&transition!="liquid")throw std::invalid_argument("unknown dense H/He transition EOS");
      cold_helium_options->dense_transition=transition=="liquid";
      const auto solid=cfg.values.contains("eos_cold_helium_deep_solid")?cfg.get("eos_cold_helium_deep_solid"):"off";
      if(solid!="off"&&solid!="on")throw std::invalid_argument("eos_cold_helium_deep_solid must be off or on");
      if(solid=="on"&&!cold_helium_options->mixture_phase)
        throw std::invalid_argument("eos_cold_helium_deep_solid requires mixture_softmin");
      cold_helium_options->deep_solid=solid=="on";
    }
    const auto enriched_core=cfg.values.contains("eos_enriched_core")?cfg.get("eos_enriched_core"):"none";
    if(enriched_core!="none" && enriched_core!="warm_liquid" && enriched_core!="separated_crystals")
      throw std::invalid_argument("eos_enriched_core must be none, warm_liquid or separated_crystals");
    if(enriched_core!="none" && !cold_helium_options)
      throw std::invalid_argument("eos_enriched_core requires eos_cold_helium");
    if(cold_helium_options) {
      cold_helium_options->enriched_core=enriched_core!="none";
      cold_helium_options->separated_core_phase=enriched_core=="separated_crystals";
      if(cold_helium_options->separated_core_phase && cold_helium_options->liquid_continuation_gamma!=200.)
        throw std::invalid_argument("separated core crystals require Gamma-200 liquid continuation");
    }
    const double core_ion_spacing=cfg.values.contains("eos_core_ion_spacing")?cfg.number("eos_core_ion_spacing"):0.;
    if(!(core_ion_spacing>=0 && core_ion_spacing<=1e-3) ||
        (core_ion_spacing>0 && enriched_core!="separated_crystals"))
      throw std::invalid_argument("eos_core_ion_spacing must lie in [0,1e-3] and requires separated_crystals");
    if(cold_helium_options)cold_helium_options->core_ion_spacing=core_ion_spacing;
    const double core_helium_impurity=cfg.values.contains("eos_core_helium_impurity")?cfg.number("eos_core_helium_impurity"):0.;
    if(!(core_helium_impurity>=0 && core_helium_impurity<.1) ||
        (core_helium_impurity>0 && enriched_core!="separated_crystals"))
      throw std::invalid_argument("eos_core_helium_impurity must lie in [0,0.1) and requires separated_crystals");
    if(cold_helium_options)cold_helium_options->core_helium_impurity=core_helium_impurity;
    const double core_helium_width=cfg.values.contains("eos_core_helium_width")?cfg.number("eos_core_helium_width"):0.;
    if(!(core_helium_width>=0 && core_helium_width<=.05) || (core_helium_width>0 && enriched_core!="separated_crystals"))
      throw std::invalid_argument("eos_core_helium_width must lie in [0,0.05] and requires separated_crystals");
    if(cold_helium_options)cold_helium_options->core_helium_width=core_helium_width;
    const double core_helium_tm_match=cfg.values.contains("eos_core_helium_tm_match")?cfg.number("eos_core_helium_tm_match"):0.;
    if(!(core_helium_tm_match>=0 && core_helium_tm_match<=1) || (core_helium_tm_match>0 && core_helium_width==0))
      throw std::invalid_argument("eos_core_helium_tm_match must lie in [0,1] and requires eos_core_helium_width");
    if(cold_helium_options)cold_helium_options->core_helium_tm_match=core_helium_tm_match;
    const double core_minimum_T=cfg.values.contains("eos_core_minimum_T")?cfg.number("eos_core_minimum_T"):1e5;
    if(!(core_minimum_T>=1 && core_minimum_T<=1e5) || (core_minimum_T<1e5 && core_helium_width==0))
      throw std::invalid_argument("eos_core_minimum_T must lie in [1000,1e5]; below 1e5 it requires eos_core_helium_width");
    if(cold_helium_options)cold_helium_options->core_minimum_temperature=core_minimum_T;
    separated_ion_phase_minimum_T=core_minimum_T;
    const double core_electron_spacing=cfg.values.contains("eos_core_electron_spacing")?cfg.number("eos_core_electron_spacing"):0.;
    if(!(core_electron_spacing>=0 && core_electron_spacing<=2.5e-4) ||
        (core_electron_spacing>0 && enriched_core!="separated_crystals"))
      throw std::invalid_argument("eos_core_electron_spacing must lie in [0,2.5e-4] and requires separated_crystals");
    if(cold_helium_options)cold_helium_options->core_electron_spacing=core_electron_spacing;
    if(!cold_helium_options && cfg.values.contains("eos_cold_helium_deep_solid"))
      throw std::invalid_argument("eos_cold_helium_deep_solid requires eos_cold_helium");
    if(cfg.values.contains("eos_crystal_continuation")) {
      const auto v=cfg.get("eos_crystal_continuation");
      if(v!="on"&&v!="off")throw std::invalid_argument("eos_crystal_continuation must be on or off");
      if(v=="on" && (!cold_helium_options || !cold_helium_options->mixture_phase || !cold_helium_options->deep_solid))
        throw std::invalid_argument("eos_crystal_continuation requires mixture_softmin and eos_cold_helium_deep_solid on");
      if(cold_helium_options)cold_helium_options->crystal_continuation=v=="on";
    }
    if(cfg.values.contains("eos_hydrogen_crystal")) {
      const auto model=cfg.get("eos_hydrogen_crystal");
      if(model!="full" && model!="reduced_classical")
        throw std::invalid_argument("eos_hydrogen_crystal must be full or reduced_classical");
      if(!cold_helium_options || !cold_helium_options->mixture_phase)
        throw std::invalid_argument("eos_hydrogen_crystal requires mixture_softmin");
      cold_helium_options->reduced_hydrogen_anharmonic=model=="reduced_classical";
    }
    if(!cold_helium_options && cfg.values.contains("eos_dense_hhe_transition"))
      throw std::invalid_argument("eos_dense_hhe_transition requires eos_cold_helium");
    if(cfg.values.contains("eos_hydrogen_layer")) {
      const auto v=cfg.get("eos_hydrogen_layer");
      if(v!="off"&&v!="liquid")throw std::invalid_argument("eos_hydrogen_layer must be off or liquid");
      if(v=="liquid") {
        if(!cold_helium_options || !cold_helium_options->dense_transition)
          throw std::invalid_argument("eos_hydrogen_layer requires eos_dense_hhe_transition liquid");
        cold_helium_options->hydrogen_layer=true;
      }
    }
    if(cfg.values.contains("eos_hhe_mixing")) {
      const auto model=cfg.get("eos_hhe_mixing");
      if(model!="linear" && model!="pc13")
        throw std::invalid_argument("eos_hhe_mixing must be linear or pc13");
      if(!cold_helium_options)
        throw std::invalid_argument("eos_hhe_mixing requires eos_cold_helium");
      cold_helium_options->nonlinear_hhe_mixing=model=="pc13";
    }
    if(!cold_helium_options && cfg.values.contains("eos_metal_liquid_continuation_gamma"))
      throw std::invalid_argument("eos_metal_liquid_continuation_gamma requires eos_cold_helium");
    const auto hhe_phase=cfg.values.contains("eos_hhe_phase")?cfg.get("eos_hhe_phase"):"same_composition";
    if(hhe_phase!="same_composition" && hhe_phase!="equilibrium")
      throw std::invalid_argument("eos_hhe_phase must be same_composition or equilibrium");
    if(hhe_phase=="equilibrium" && (!cold_helium_options || !cold_helium_options->mixture_phase
        || !cold_helium_options->nonlinear_hhe_mixing
        || !cold_helium_options->reduced_hydrogen_anharmonic
        || cold_helium_options->liquid_continuation_gamma!=200.))
      throw std::invalid_argument("eos_hhe_phase equilibrium requires mixture_softmin, pc13, reduced_classical hydrogen and liquid continuation Gamma=200");
    // Dilute-H admission (proton quantum parameter <= 12) and the supercooled-liquid comparison limit of
    // the equilibrium phase model. Defaults reproduce the assessed 1e-5 and Gamma_He=250.
    const double ultratrace_hydrogen=cfg.values.contains("eos_ultratrace_hydrogen")?cfg.number("eos_ultratrace_hydrogen"):1e-5;
    const double phase_liquid_gamma=cfg.values.contains("eos_hhe_liquid_gamma_max")?cfg.number("eos_hhe_liquid_gamma_max"):250;
    if(!(ultratrace_hydrogen>=1e-6 && ultratrace_hydrogen<=1e-4) || !(phase_liquid_gamma>=250 && phase_liquid_gamma<=1200)
        || ((ultratrace_hydrogen!=1e-5 || phase_liquid_gamma!=250) && hhe_phase!="equilibrium"))
      throw std::invalid_argument("eos_ultratrace_hydrogen (1e-6 to 1e-4) and eos_hhe_liquid_gamma_max (250 to 1200) require eos_hhe_phase equilibrium");
    const double bc22_extension=cfg.values.contains("eos_bc22_proton_extension")?cfg.number("eos_bc22_proton_extension"):0;
    if((bc22_extension!=0 && bc22_extension!=1) || (bc22_extension==1 && (!cold_helium_options || !cold_helium_options->mixture_phase)))
      throw std::invalid_argument("eos_bc22_proton_extension must be 0 or 1 and requires eos_cold_helium mixture_softmin");
    const double trace_quantum=cfg.values.contains("eos_trace_quantum_extension")?cfg.number("eos_trace_quantum_extension"):0;
    if((trace_quantum!=0 && trace_quantum!=1) || (trace_quantum==1 && (!cold_helium_options || !cold_helium_options->mixture_phase)))
      throw std::invalid_argument("eos_trace_quantum_extension must be 0 or 1 and requires eos_cold_helium mixture_softmin");
    if(cold_helium_options)cold_helium_options->trace_quantum_extension=trace_quantum==1;
    const double crystal_quantum=cfg.values.contains("eos_crystal_quantum_extension")?cfg.number("eos_crystal_quantum_extension"):0;
    if((crystal_quantum!=0 && crystal_quantum!=1) || (crystal_quantum==1 && (!cold_helium_options || !cold_helium_options->mixture_phase)))
      throw std::invalid_argument("eos_crystal_quantum_extension must be 0 or 1 and requires eos_cold_helium mixture_softmin");
    if(cold_helium_options)cold_helium_options->crystal_quantum_extension=crystal_quantum==1;
    const double warm_mixture=cfg.values.contains("eos_warm_liquid_mixture_coupling")?cfg.number("eos_warm_liquid_mixture_coupling"):0;
    if((warm_mixture!=0 && warm_mixture!=1) || (warm_mixture==1 && (!cold_helium_options || !cold_helium_options->mixture_phase)))
      throw std::invalid_argument("eos_warm_liquid_mixture_coupling must be 0 or 1 and requires eos_cold_helium mixture_softmin");
    if(cold_helium_options)cold_helium_options->warm_liquid_mixture_coupling=warm_mixture==1;
    const auto ionic_model=cfg.values.contains("eos_ionic_model")?cfg.get("eos_ionic_model"):"source";
    if(ionic_model!="source" && ionic_model!="pc13")
      throw std::invalid_argument("eos_ionic_model must be source or pc13");
    if(ionic_model=="pc13" && !cold_helium_options)
      throw std::invalid_argument("eos_ionic_model pc13 requires eos_cold_helium");
    const double proton_exchange=cfg.values.contains("eos_proton_exchange_extension")?cfg.number("eos_proton_exchange_extension"):0;
    if((proton_exchange!=0 && proton_exchange!=1) || (proton_exchange==1 && bc22_extension!=1))
      throw std::invalid_argument("eos_proton_exchange_extension must be 0 or 1 and requires eos_bc22_proton_extension 1");
    const double exchange_scale=cfg.values.contains("eos_proton_exchange_scale")?cfg.number("eos_proton_exchange_scale"):0;
    if(!(exchange_scale>=0 && exchange_scale<=1) || (exchange_scale>0 && !cold_helium_options))
      throw std::invalid_argument("eos_proton_exchange_scale must be between 0 and 1 and requires eos_cold_helium");
    const double cold_trace=cfg.values.contains("eos_cold_trace_hydrogen")?cfg.number("eos_cold_trace_hydrogen"):0;
    if((cold_trace!=0 && cold_trace!=1) || (cold_trace==1 && trace_quantum!=1))
      throw std::invalid_argument("eos_cold_trace_hydrogen must be 0 or 1 and requires eos_trace_quantum_extension 1");
    const double dilute_band=cfg.values.contains("eos_dilute_hydrogen_band")?cfg.number("eos_dilute_hydrogen_band"):0;
    if((dilute_band!=0 && dilute_band!=1) || (dilute_band==1 && (cold_trace!=1 || hhe_phase!="equilibrium")))
      throw std::invalid_argument("eos_dilute_hydrogen_band must be 0 or 1 and requires cold trace hydrogen and equilibrium phases");
    const double warm_start=cfg.values.contains("eos_hhe_phase_warm_start")?cfg.number("eos_hhe_phase_warm_start"):0;
    const double hhe_trace_margin=cfg.values.contains("eos_hhe_trace_margin")?cfg.number("eos_hhe_trace_margin"):.1;
    if(!(hhe_trace_margin>=-1 && hhe_trace_margin<=.1))throw std::invalid_argument("eos_hhe_trace_margin must lie in [-1,0.1]");
    ion_mixture_phase_cold_interface=hhe_trace_margin<0;
    const double thermal_jacobian=cfg.values.contains("structure_thermal_heat_jacobian")?cfg.number("structure_thermal_heat_jacobian"):0.;
    if(thermal_jacobian!=0 && thermal_jacobian!=1)throw std::invalid_argument("structure_thermal_heat_jacobian must be 0 or 1");
    thermal_heat_consistent_jacobian=thermal_jacobian==1;
    const double env_heat=cfg.values.contains("envelope_heat_column")?cfg.number("envelope_heat_column"):0.;
    if(env_heat!=0 && env_heat!=1)throw std::invalid_argument("envelope_heat_column must be 0 or 1");
    envelope_heat_column=env_heat==1;
    cold_first_law_limit=cfg.values.contains("cold_first_law_limit")?cfg.number("cold_first_law_limit"):1e-3;
    const double crystal_ex=cfg.values.contains("fingering_coulomb_crystal_exclusion")?cfg.number("fingering_coulomb_crystal_exclusion"):0.;
    if(crystal_ex!=0 && crystal_ex!=1)throw std::invalid_argument("fingering_coulomb_crystal_exclusion must be 0 or 1");
    fingering_coulomb_crystal_exclusion=crystal_ex==1;
    if(!(cold_first_law_limit>0 && cold_first_law_limit<=1e-3))throw std::invalid_argument("cold_first_law_limit must lie in (0,1e-3]");
    fingering_metal_trace_ratio=cfg.values.contains("fingering_metal_trace_ratio")?cfg.number("fingering_metal_trace_ratio"):1e-6;
    if(!(fingering_metal_trace_ratio>=1e-6 && fingering_metal_trace_ratio<=1e-3))throw std::invalid_argument("fingering_metal_trace_ratio must lie in [1e-6,1e-3]");
    if((warm_start!=0 && warm_start!=1) || (warm_start==1 && hhe_phase!="equilibrium"))
      throw std::invalid_argument("eos_hhe_phase_warm_start must be 0 or 1 and requires eos_hhe_phase equilibrium");
    const double phase_reuse=cfg.values.contains("eos_hhe_phase_reuse_radius")?cfg.number("eos_hhe_phase_reuse_radius"):0;
    if(!(phase_reuse>=0 && phase_reuse<=1e-3) || (phase_reuse>0 && hhe_phase!="equilibrium"))
      throw std::invalid_argument("eos_hhe_phase_reuse_radius must lie in [0,1e-3] and requires eos_hhe_phase equilibrium");
    const double interface_window=cfg.values.contains("eos_interface_liquid_window")?cfg.number("eos_interface_liquid_window"):0;
    if((interface_window!=0 && interface_window!=1) || (interface_window==1 && warm_mixture!=1))
      throw std::invalid_argument("eos_interface_liquid_window must be 0 or 1 and requires eos_warm_liquid_mixture_coupling 1");
    const double liquid_extension=cfg.values.contains("eos_hhe_liquid_extension")?cfg.number("eos_hhe_liquid_extension"):0;
    if((liquid_extension!=0 && liquid_extension!=1) ||
       (liquid_extension==1 && (interface_window!=1 || dilute_band!=1 || hhe_phase!="equilibrium")))
      throw std::invalid_argument("eos_hhe_liquid_extension must be 0 or 1 and requires the interface liquid window, dilute hydrogen band and equilibrium phases");
    const double mixed_solid=cfg.values.contains("eos_hhe_mixed_solid_extension")?cfg.number("eos_hhe_mixed_solid_extension"):0;
    if((mixed_solid!=0 && mixed_solid!=1) || (mixed_solid==1 && liquid_extension!=1))
      throw std::invalid_argument("eos_hhe_mixed_solid_extension must be 0 or 1 and requires eos_hhe_liquid_extension 1");
    const auto proton_polarization=cfg.values.contains("eos_hhe_proton_polarization")?cfg.get("eos_hhe_proton_polarization"):"phase_specific";
    if(proton_polarization!="phase_specific" && proton_polarization!="shared_liquid" && proton_polarization!="melting_matched")
      throw std::invalid_argument("eos_hhe_proton_polarization must be phase_specific, shared_liquid or melting_matched");
    if(proton_polarization!="phase_specific" && mixed_solid!=1)
      throw std::invalid_argument("conditional proton polarization requires eos_hhe_mixed_solid_extension 1");
    const double trace_solid=cfg.values.contains("eos_hhe_trace_solid")?cfg.number("eos_hhe_trace_solid"):0;
    const auto hydrogen_freezing=cfg.values.contains("eos_hydrogen_freezing")?
        cfg.get("eos_hydrogen_freezing"):"off";
    if(hydrogen_freezing!="off" && hydrogen_freezing!="unshifted" && hydrogen_freezing!="screened_rs200")
      throw std::invalid_argument("eos_hydrogen_freezing must be off, unshifted or screened_rs200");
    if(proton_polarization=="melting_matched" && hydrogen_freezing!="screened_rs200")
      throw std::invalid_argument("melting_matched proton polarization requires eos_hydrogen_freezing screened_rs200");
    if(hydrogen_freezing=="off" && phase_liquid_gamma>600)
      throw std::invalid_argument("eos_hhe_liquid_gamma_max above600 requires conditional hydrogen freezing");
    if(hydrogen_freezing!="off" && (hhe_phase!="equilibrium" || proton_polarization=="phase_specific"
        || proton_exchange!=1 || interface_window!=1 || trace_solid!=1))
      throw std::invalid_argument("hydrogen freezing requires equilibrium phases, shared or melting-matched proton polarization, proton exchange, interface liquid and trace-solid options");
    if((trace_solid!=0 && trace_solid!=1) || (trace_solid==1 &&
        (hhe_phase!="equilibrium" || !cold_helium_options || !cold_helium_options->deep_solid)))
      throw std::invalid_argument("eos_hhe_trace_solid must be 0 or 1 and requires equilibrium phases and the deep solid reference");
    const double interface_latent=cfg.values.contains("eos_interface_latent_scale")?cfg.number("eos_interface_latent_scale"):0;
    if(!(interface_latent>=0 && interface_latent<=1) || (interface_latent>0 && interface_window!=1))
      throw std::invalid_argument("eos_interface_latent_scale must be between 0 and 1 and requires eos_interface_liquid_window 1");
    if(cold_helium_options) {
      cold_helium_options->interface_liquid_window=interface_window==1;
      cold_helium_options->hhe_liquid_composition_extension=liquid_extension==1;
      cold_helium_options->hhe_mixed_solid_extension=mixed_solid==1;
      cold_helium_options->hhe_proton_polarization=proton_polarization=="shared_liquid"?ProtonPolarization::shared_liquid:
          proton_polarization=="melting_matched"?ProtonPolarization::melting_matched:ProtonPolarization::phase_specific;
      cold_helium_options->hhe_trace_solid=trace_solid==1;
      if(hydrogen_freezing!="off")cold_helium_options->hydrogen_layer_min_T=ion_mixture_phase_cold_interface?1.:5000.;
      cold_helium_options->hydrogen_freezing=hydrogen_freezing=="off"?HydrogenFreezing::off:
          hydrogen_freezing=="unshifted"?HydrogenFreezing::unshifted:HydrogenFreezing::screened_rs200;
      cold_helium_options->interface_latent_scale=interface_latent;
      cold_helium_options->phase_reuse_radius=phase_reuse;
      cold_helium_options->phase_warm_start=warm_start==1;
      cold_helium_options->hhe_trace_margin=hhe_trace_margin;
      cold_helium_options->cold_trace_hydrogen=cold_trace==1;
      cold_helium_options->dilute_hydrogen_band=dilute_band==1;
      cold_helium_options->proton_exchange_extension=proton_exchange==1;
      cold_helium_options->proton_exchange_scale=exchange_scale;
      cold_helium_options->bc22_proton_extension=bc22_extension==1;
      cold_helium_options->ultratrace_hydrogen=ultratrace_hydrogen;
      if(cfg.values.contains("eos_alignment_entropy_fade"))cold_helium_options->alignment_entropy_fade=cfg.number("eos_alignment_entropy_fade");
      cold_helium_options->phase_liquid_gamma=phase_liquid_gamma;
    }
    const double solid_mobility=cfg.values.contains("solid_ion_mobility_fraction")?
        cfg.number("solid_ion_mobility_fraction"):-1.;
    if(cfg.values.contains("solid_ion_mobility_fraction") &&
       (!(std::isfinite(solid_mobility)&&solid_mobility>=0&&solid_mobility<=1)||
        !cold_helium_options || !cold_helium_options->mixture_phase))
      throw std::invalid_argument("solid_ion_mobility_fraction requires mixture_softmin and a value in [0,1]");
    // Optional trace radioactive heating (radioactive_heating.hpp). Off by default.
    const auto radioactive_mode=cfg.values.contains("radioactive_heating")?cfg.get("radioactive_heating"):"off";
    // Trace Li-7 depletion diagnostic (history only; no physical feedback).
    const auto lithium_mode=cfg.values.contains("lithium_diagnostic")?cfg.get("lithium_diagnostic"):"off";
    if(lithium_mode!="off" && lithium_mode!="on")throw std::invalid_argument("lithium_diagnostic must be off or on");
    const bool lithium_on=lithium_mode=="on";
    LithiumDiagnostic lithium;
    // Private: active O/Ne/Fe/residual inert-metal group sidecar (metal_group_sidecar.hpp). Off by default; it does
    // not change the stellar model unless metal_group_feedback is on. With feedback, the group definition, mobility
    // and solid treatment are physics and enter the restart identity; numeric reuse spacing does not.
    const auto group_mode=cfg.values.contains("metal_group_sidecar")?cfg.get("metal_group_sidecar"):"off";
    if(group_mode!="off" && group_mode!="on")throw std::invalid_argument("metal_group_sidecar must be off or on");
    const bool groups_on=group_mode=="on";
    const auto group_start=cfg.values.contains("metal_group_sidecar_start")?cfg.get("metal_group_sidecar_start"):"mixed_only";
    if(group_start!="mixed_only" && group_start!="pattern")
      throw std::invalid_argument("metal_group_sidecar_start must be mixed_only or pattern");
    MetalGroupSidecarOptions group_options;
    if(cfg.values.contains("metal_group_sidecar_mobility"))group_options.mobility=cfg.number("metal_group_sidecar_mobility");
    if(cfg.values.contains("metal_group_sidecar_substeps"))group_options.substeps=int(cfg.number("metal_group_sidecar_substeps"));
    if(cfg.values.contains("metal_group_sidecar_solid_mobility"))group_options.solid_mobility=cfg.number("metal_group_sidecar_solid_mobility");
    if(cfg.values.contains("metal_group_sidecar_matching_bound"))group_options.matching_bound=cfg.number("metal_group_sidecar_matching_bound");
    if(cfg.values.contains("metal_group_sidecar_fallback"))group_options.fallback=int(cfg.number("metal_group_sidecar_fallback"));
    if(!(group_options.matching_bound>1)||(group_options.fallback!=0&&group_options.fallback!=1))
      throw std::invalid_argument("metal_group_sidecar matching_bound must exceed 1 and fallback must be 0 or 1");
    if(!(group_options.solid_mobility>=0 && group_options.solid_mobility<=1))
      throw std::invalid_argument("metal_group_sidecar_solid_mobility must lie in [0,1]");
    MetalGroupSidecar groups;
    // Feed the sidecar's group shares into the material (EOS correction and conduction). Shares are held
    // fixed inside each implicit stellar step and advanced between accepted steps; the fixed-structure energy jump of
    // each share update is measured and logged (not silently absorbed).
    const auto feedback_mode=cfg.values.contains("metal_group_feedback")?cfg.get("metal_group_feedback"):"off";
    if(feedback_mode!="off" && feedback_mode!="on")throw std::invalid_argument("metal_group_feedback must be off or on");
    const bool feedback_on=feedback_mode=="on";
    if(feedback_on && !groups_on)throw std::invalid_argument("metal_group_feedback requires metal_group_sidecar on");
    // Optional in-step coupling of the group/share update: on every trial path (full, first and second half) the
    // controller applies the copied group update, any post-group mixing and an energy-conserving temperature
    // completion at fixed density, after that path's evolution solve and its audit. The step-doubling norm then
    // sees the update; a refusal is an ordinary rejected trial; nothing is published or accumulated before
    // acceptance. Splitting approximation (local energy at fixed density); default off.
    const auto group_energy_mode=cfg.values.contains("metal_group_energy")?cfg.get("metal_group_energy"):"off";
    if(group_energy_mode!="off" && group_energy_mode!="in_step" && group_energy_mode!="mixed_in_step"
        && group_energy_mode!="thermal_in_step")
      throw std::invalid_argument("metal_group_energy must be off, in_step, mixed_in_step or thermal_in_step");
    const bool group_thermal_energy=group_energy_mode=="thermal_in_step";
    const bool group_mixed_energy=group_energy_mode=="mixed_in_step";
    const bool group_in_step=group_energy_mode!="off";
    if(group_in_step && !feedback_on)throw std::invalid_argument("metal_group_energy requires metal_group_feedback on");
    const double group_energy_guard=cfg.values.contains("metal_group_energy_temperature_guard")?cfg.number("metal_group_energy_temperature_guard"):.02;
    if(!(group_energy_guard>0 && group_energy_guard<=.05))throw std::invalid_argument("metal_group_energy_temperature_guard must lie in (0,0.05]");
    if(cfg.values.contains("metal_group_correction_reuse")) {
      if(!feedback_on)throw std::invalid_argument("metal_group_correction_reuse requires metal_group_feedback on");
      set_group_correction_reuse(cfg.number("metal_group_correction_reuse"),
          cfg.values.contains("metal_group_correction_reuse_verify") && cfg.number("metal_group_correction_reuse_verify")==1);
    }
    if(radioactive_mode!="off" && radioactive_mode!="finite_inventory")
      throw std::invalid_argument("radioactive_heating must be off or finite_inventory");
    RadioactiveOptions radioactive_options;
    for(const auto& [key,option_value]:std::map<std::string,double*>{
        {"radioactive_electron_capture_rate_factor",&radioactive_options.electron_capture_rate_factor},
        {"radioactive_proton_lifetime_years",&radioactive_options.proton_lifetime_years},
        {"radioactive_proton_deposited_fraction",&radioactive_options.proton_deposited_fraction}})
      if(cfg.values.contains(key)) {
        if(radioactive_mode=="off")throw std::invalid_argument(key+" requires radioactive_heating finite_inventory");
        *option_value=cfg.number(key.c_str());
      }
    std::optional<RadioactiveHeating> radioactive;
    if(radioactive_mode=="finite_inventory")radioactive.emplace(radioactive_options);
    fs::path cold_eos_path;
    if(cfg.values.contains("eos_cold_potential"))cold_eos_path=path("eos_cold_potential");
    const auto conduction_path=path("conduction"),atmosphere_path=path("atmosphere"),collision_path=path("collisions"),composition_path=path("composition");
    const auto electron_pair_model=cfg.values.contains("electron_pair_model")
        ?cfg.get("electron_pair_model"):"tabulated";
    if(electron_pair_model!="tabulated" && electron_pair_model!="degenerate_limit")
      throw std::invalid_argument("unknown electron pair model");
    const auto conduction_envelope=cfg.values.contains("conduction_envelope")
        ?cfg.get("conduction_envelope"):"temperature_join";
    if(conduction_envelope!="temperature_join" && conduction_envelope!="ionized"
        && conduction_envelope!="molecular_hydrogen")
      throw std::invalid_argument("unknown conduction envelope selection");
    const bool ionized_interior=conduction_envelope!="temperature_join";
    const double molecular_conduction_scale=cfg.values.contains("molecular_conduction_scale")
        ?cfg.number("molecular_conduction_scale"):1;
    if(!std::isfinite(molecular_conduction_scale) || molecular_conduction_scale<.1 || molecular_conduction_scale>10
        || (conduction_envelope!="molecular_hydrogen" && molecular_conduction_scale!=1))
      throw std::invalid_argument("invalid molecular conduction scale");
    fs::path cold_opacity_path;
    if(cfg.values.contains("opacity_cold_dense"))cold_opacity_path=path("opacity_cold_dense");
    const double cold_opacity_scale=cfg.values.contains("opacity_cold_dense_scale")
        ?cfg.number("opacity_cold_dense_scale"):1;
    if(!std::isfinite(cold_opacity_scale) || cold_opacity_scale<.1 || cold_opacity_scale>10
        || (cold_opacity_path.empty() && cold_opacity_scale!=1))
      throw std::invalid_argument("invalid cold dense-gas opacity selection");
    const double conductive_opacity=cfg.values.contains("opacity_conductive_interior")
        ?cfg.number("opacity_conductive_interior"):0;
    const double conductive_opacity_scale=cfg.values.contains("opacity_conductive_scale")
        ?cfg.number("opacity_conductive_scale"):1;
    const double conductive_opacity_uncertainty=cfg.values.contains("opacity_conductive_interior_uncertainty")
        ?cfg.number("opacity_conductive_interior_uncertainty"):.001;
    if((conductive_opacity!=0 && conductive_opacity!=1) || !std::isfinite(conductive_opacity_scale)
        || conductive_opacity_scale<.1 || conductive_opacity_scale>10
        || !std::isfinite(conductive_opacity_uncertainty) || conductive_opacity_uncertainty<=0
        || conductive_opacity_uncertainty>.01
        || (conductive_opacity==0 && (conductive_opacity_scale!=1 || conductive_opacity_uncertainty!=.001)))
      throw std::invalid_argument("invalid conductive-interior radiative opacity selection");
    const double envelope_opacity=cfg.values.contains("opacity_conductive_envelope")
        ?cfg.number("opacity_conductive_envelope"):0;
    const double envelope_opacity_scale=cfg.values.contains("opacity_conductive_envelope_scale")
        ?cfg.number("opacity_conductive_envelope_scale"):1;
    const double envelope_opacity_uncertainty=cfg.values.contains("opacity_conductive_envelope_uncertainty")
        ?cfg.number("opacity_conductive_envelope_uncertainty"):.001;
    if((envelope_opacity!=0 && envelope_opacity!=1) || !std::isfinite(envelope_opacity_scale)
        || envelope_opacity_scale<.01 || envelope_opacity_scale>100 || (envelope_opacity==0 && envelope_opacity_scale!=1)
        || !std::isfinite(envelope_opacity_uncertainty) || envelope_opacity_uncertainty<=0 || envelope_opacity_uncertainty>.01
        || (envelope_opacity==0 && envelope_opacity_uncertainty!=.001))
      throw std::invalid_argument("invalid conductive-envelope opacity selection");
    const double plasma_cutoff=cfg.values.contains("opacity_plasma_cutoff")?cfg.number("opacity_plasma_cutoff"):0;
    const double plasma_cutoff_base=cfg.values.contains("opacity_plasma_cutoff_base")
        ?cfg.number("opacity_plasma_cutoff_base"):1e-6;
    if((plasma_cutoff!=0 && plasma_cutoff!=1) || !(plasma_cutoff_base>=1e-10 && plasma_cutoff_base<=1e-2)
        || (plasma_cutoff==0 && plasma_cutoff_base!=1e-6))
      throw std::invalid_argument("invalid plasma-cutoff opacity selection");
    std::optional<RadiativeOpacity::Extension> opacity_extension;
    if(cfg.values.contains("opacity_hydrogen_response")) {
      opacity_extension=RadiativeOpacity::Extension{path("opacity_hydrogen_response"),
        cfg.number("opacity_minimum_Z"),cfg.number("opacity_maximum_Z"),cfg.number("opacity_maximum_X")};
      if(cfg.values.contains("opacity_dense_hydrogen_maximum_logR"))
        opacity_extension->dense_hydrogen_maximum_logR=cfg.number("opacity_dense_hydrogen_maximum_logR");
      if(cfg.values.contains("opacity_dense_hydrogen_maximum_logT"))
        opacity_extension->dense_hydrogen_maximum_logT=cfg.number("opacity_dense_hydrogen_maximum_logT");
    }
    fs::path main_atmosphere_path;
    AtmosphereOverlap::Options atmosphere_join;
    const fs::path pressure_matched_path=cfg.values.contains("atmosphere_pressure_matched")
        ?path("atmosphere_pressure_matched"):fs::path{};
    const fs::path pressure_warm_path=cfg.values.contains("atmosphere_pressure_matched_warm")
        ?path("atmosphere_pressure_matched_warm"):fs::path{};
    const double pressure_join_low=pressure_warm_path.empty()?0:cfg.number("atmosphere_pressure_join_low_K");
    const double pressure_join_high=pressure_warm_path.empty()?0:cfg.number("atmosphere_pressure_join_high_K");
    if(!pressure_warm_path.empty() && pressure_matched_path.empty())
      throw std::invalid_argument("pressure warm atmosphere requires atmosphere_pressure_matched");
    if(cfg.values.contains("atmosphere_main_sequence")) {
      main_atmosphere_path=path("atmosphere_main_sequence");
      atmosphere_join={cfg.number("atmosphere_join_log_g_low"),cfg.number("atmosphere_join_log_g_high"),
        cfg.number("atmosphere_join_hydrogen_low"),cfg.number("atmosphere_join_hydrogen_high")};
    }
    const double mass=cfg.number("mass_Msun")*constants::Msun,radius=cfg.number("initial_radius_Rsun")*constants::Rsun;
    const double teff=cfg.number("initial_Teff_K"),entropy_loss=cfg.number("initial_entropy_loss");
    const double species_mobility_scale=cfg.values.contains("microscopic_mobility_scale")?cfg.number("microscopic_mobility_scale"):1.;
    if(species_mobility_scale<0 || species_mobility_scale>10)throw std::invalid_argument("microscopic_mobility_scale must lie in [0,10]");
    const double count=cfg.number("points"),threads=cfg.number("zone_threads"),minimum_temperature=cfg.number("screened_minimum_T_K");
    const double cold_floor_T=cfg.values.contains("screened_cold_minimum_T_K")?cfg.number("screened_cold_minimum_T_K"):0.;
    const double cold_floor_rho=cfg.values.contains("screened_cold_minimum_density")?cfg.number("screened_cold_minimum_density"):600.;
    if(!std::isfinite(cold_floor_T) || !std::isfinite(cold_floor_rho) || cold_floor_rho<600
        || (cold_floor_T!=0 && !(cold_floor_T>=15000 && cold_floor_T<minimum_temperature)))
      throw std::invalid_argument("cold screened transport requires 15000 K <= minimum T < hot minimum, rho >= 600 g/cm3; T=0 disables");
    const double trace_metal_cutoff=cfg.values.contains("screened_trace_metal_cutoff")?cfg.number("screened_trace_metal_cutoff"):0.;
    if(!std::isfinite(trace_metal_cutoff) || trace_metal_cutoff<0 || trace_metal_cutoff>1e-12)
      throw std::invalid_argument("screened_trace_metal_cutoff must lie in [0,1e-12]");
    const double envelope_trace_cutoff=cfg.values.contains("screened_envelope_trace_metal_cutoff")
        ?cfg.number("screened_envelope_trace_metal_cutoff"):0.;
    if(!std::isfinite(envelope_trace_cutoff) || envelope_trace_cutoff<0 || envelope_trace_cutoff>1e-8)
      throw std::invalid_argument("screened_envelope_trace_metal_cutoff must lie in [0,1e-8]");
    const auto metal_flux=cfg.values.contains("screened_metal_flux")?cfg.get("screened_metal_flux"):"centered";
    if(metal_flux!="centered" && metal_flux!="exponential")
      throw std::invalid_argument("screened_metal_flux must be centered or exponential");
    double dt=cfg.number("initial_step_years")*year;const double maximum_dt=cfg.number("maximum_step_years")*year;
    const double structure_tolerance=cfg.number("structure_tolerance"),species_tolerance=cfg.number("species_tolerance"),energy_tolerance=cfg.number("energy_tolerance");
    const double abundance_tolerance=cfg.number("coupling_abundance_tolerance");
    const double inventory_tolerance=cfg.number("inventory_abundance_tolerance");
    const double inventory_energy=cfg.values.contains("inventory_energy_tolerance")?cfg.number("inventory_energy_tolerance"):1e-8;
    if(!std::isfinite(inventory_energy) || inventory_energy<=0 || inventory_energy>1e-3)
      throw std::invalid_argument("inventory_energy_tolerance must be positive and at most 1e-3");
    const auto structure_prediction=cfg.values.contains("structure_prediction")?cfg.get("structure_prediction"):"none";
    if(structure_prediction!="none" && structure_prediction!="linear")
      throw std::invalid_argument("unknown structure prediction method");
    const double collision_radius=cfg.values.contains("collision_taylor_radius")?cfg.number("collision_taylor_radius"):0;
    const double collision_verify=cfg.values.contains("collision_verify_reuse")?cfg.number("collision_verify_reuse"):0;
    if(!(collision_radius>=0 && collision_radius<=1e-4 && (collision_verify==0 || collision_verify==1))
        || (collision_verify!=0 && collision_radius==0))
      throw std::invalid_argument("invalid collision reuse settings");
    const auto optional_number=[&](const char* key) {return cfg.values.contains(key)?cfg.number(key):0.;};
    const double initial_D_heat_limit=cfg.values.contains("initial_deuterium_heat_limit")
        ?cfg.number("initial_deuterium_heat_limit"):1e-4;
    if(!std::isfinite(initial_D_heat_limit) || initial_D_heat_limit<=0 || initial_D_heat_limit>1e-3)
      throw std::invalid_argument("initial_deuterium_heat_limit must lie in (0,0.001]");
    const double low_dense_max_logR=cfg.values.contains("opacity_low_dense_bound_max_logR")?cfg.number("opacity_low_dense_bound_max_logR"):0.;
    const double low_dense_scale=cfg.values.contains("opacity_low_dense_bound_scale")?cfg.number("opacity_low_dense_bound_scale"):1.;
    if(!((low_dense_max_logR==0 && low_dense_scale==1) ||
         (low_dense_max_logR>6.1 && low_dense_max_logR<=8 && low_dense_scale>=.01 && low_dense_scale<=100)))
      throw std::invalid_argument("invalid cool dense opacity approximation");
    const double conduction_low_T_spitzer=cfg.values.contains("conduction_low_T_spitzer")?cfg.number("conduction_low_T_spitzer"):0.;
    if(conduction_low_T_spitzer!=0 && conduction_low_T_spitzer!=1)
      throw std::invalid_argument("conduction_low_T_spitzer must be 0 or 1");
    const double envelope_base_floor=cfg.values.contains("envelope_minimum_base_T_K")?cfg.number("envelope_minimum_base_T_K"):1e4;
    if(!(envelope_base_floor>=1 && envelope_base_floor<=1e4))
      throw std::invalid_argument("envelope_minimum_base_T_K must lie in [2000,10000]");
    const double relaxed_intervals=optional_number("relaxed_intervals");
    const double relaxed_factor=cfg.values.contains("relaxed_accuracy_factor")?cfg.number("relaxed_accuracy_factor"):1.;
    if(!std::isfinite(relaxed_intervals) || relaxed_intervals<0 || relaxed_intervals>16
        || std::floor(relaxed_intervals)!=relaxed_intervals || !std::isfinite(relaxed_factor)
        || relaxed_factor<1 || relaxed_factor>10 || (relaxed_intervals==0 && relaxed_factor!=1)
        || relaxed_factor*structure_tolerance>.01 || relaxed_factor*species_tolerance>.002)
      throw std::invalid_argument("invalid periodic accuracy settings");
    const double envelope_jacobian_radius=optional_number("envelope_jacobian_radius");
    if(!std::isfinite(envelope_jacobian_radius) || envelope_jacobian_radius<0 || envelope_jacobian_radius>.01)
      throw std::invalid_argument("envelope_jacobian_radius must lie in [0,0.01]");
    const double eos_radius=optional_number("eos_taylor_radius");
    const double buoyancy_spacing=optional_number("buoyancy_reuse_spacing");
    const double screening_spacing=optional_number("screening_reuse_spacing");
    const double quantum_screening=optional_number("quantum_screening_zeta_max");
    if(!std::isfinite(quantum_screening) || quantum_screening<0 || quantum_screening>1.6)
      throw std::invalid_argument("quantum_screening_zeta_max must lie in [0,1.6]");
    const double quantum_fuel_limit=optional_number("quantum_burning_fuel_limit");
    if(!std::isfinite(quantum_fuel_limit) || quantum_fuel_limit<0 || quantum_fuel_limit>1e-6
        || (quantum_fuel_limit>0 && quantum_screening==0))
      throw std::invalid_argument("quantum_burning_fuel_limit requires quantum screening and must lie in [0,1e-6]");
    const auto dense_nuclear=cfg.values.contains("dense_nuclear_model")?cfg.get("dense_nuclear_model"):"none";
    const double dense_rate_scale=cfg.values.contains("dense_nuclear_rate_scale")?cfg.number("dense_nuclear_rate_scale"):1.;
    if(!(dense_rate_scale>=1e-6 && dense_rate_scale<=1e6))throw std::invalid_argument("dense_nuclear_rate_scale must lie in [1e-6,1e6]");
    const double dense_pairing=cfg.values.contains("dense_nuclear_pairing")?cfg.number("dense_nuclear_pairing"):0.;
    if(!(dense_pairing>=0 && dense_pairing<=100))throw std::invalid_argument("dense_nuclear_pairing must lie in [0,100]");
    DenseNuclearModel dense_model=DenseNuclearModel::none;
    if(dense_nuclear=="uniform_optimal")dense_model=DenseNuclearModel::uniform_optimal;
    else if(dense_nuclear=="uniform_high")dense_model=DenseNuclearModel::uniform_high;
    else if(dense_nuclear!="none")throw std::invalid_argument("unknown dense_nuclear_model");
    if(dense_model!=DenseNuclearModel::none&&(quantum_screening!=1.6||quantum_fuel_limit!=0))
      throw std::invalid_argument("dense_nuclear_model requires quantum_screening_zeta_max1.6 and no fuel omission");
    const double verify_responses=optional_number("verify_response_reuse");
    const double linearized_burning=optional_number("linearized_burning");
    if(linearized_burning!=0 && linearized_burning!=1)
      throw std::invalid_argument("linearized_burning must be zero or one");
    const double inexact_species=optional_number("inexact_species_iterations");
    if(inexact_species!=0 && inexact_species!=1)
      throw std::invalid_argument("inexact_species_iterations must be zero or one");
    const double local_species=optional_number("metal_species_local_tolerance");
    const double species_tolerance_scale=optional_number("metal_species_tolerance_scale_years");
    const double species_stall=optional_number("metal_species_stall_tolerance");
    const double adaptive_damping=optional_number("species_adaptive_damping");
    if(adaptive_damping!=0 && adaptive_damping!=1)throw std::invalid_argument("species_adaptive_damping must be 0 or 1");
    if(!std::isfinite(local_species) || local_species<0
        || local_species>std::min(1e-4,.05*species_tolerance))
      throw std::invalid_argument("metal species local tolerance must remain below time accuracy and at most 1e-4");
    const double abundance_cap=cfg.values.contains("abundance_cap")?cfg.number("abundance_cap"):.001;
    if(!std::isfinite(abundance_cap) || abundance_cap<=0 || abundance_cap>1)
      throw std::invalid_argument("abundance cap must lie in (0,0.04]");
    const double abundance_step_target=optional_number("abundance_step_target");
    if(!std::isfinite(abundance_step_target) || abundance_step_target<0 || abundance_step_target>1)
      throw std::invalid_argument("abundance_step_target must lie in [0,1]");
    const double failure_fraction=optional_number("convergence_failure_fraction");
    const double target_sliver=optional_number("target_sliver_fraction");
    if(!(target_sliver>=0 && target_sliver<=.1))throw std::invalid_argument("target_sliver_fraction must lie in [0,0.1]");
    const double failure_growth=cfg.values.contains("convergence_failure_memory_growth")?cfg.number("convergence_failure_memory_growth"):1.02;
    const double quiet_steps=optional_number("convergence_failure_quiet_steps");
    const double quiet_error=cfg.values.contains("convergence_failure_quiet_error")?cfg.number("convergence_failure_quiet_error"):.25;
    const double quiet_growth=cfg.values.contains("convergence_failure_quiet_growth")?cfg.number("convergence_failure_quiet_growth"):1.25;
    if(!(quiet_steps>=0 && quiet_steps<=100 && std::floor(quiet_steps)==quiet_steps) || !(quiet_error>0 && quiet_error<=1)
        || !(quiet_growth>=1 && quiet_growth<=1.5))
      throw std::invalid_argument("convergence_failure_quiet_steps must be an integer in [0,100], quiet_error in (0,1], quiet_growth in [1,1.5]");
    if(!(failure_fraction>=0 && failure_fraction<1) || !(failure_growth>=1 && failure_growth<=1.5))
      throw std::invalid_argument("convergence_failure_fraction must lie in [0,1) and convergence_failure_memory_growth in [1,1.5]");
    const double cap_after_mixing=optional_number("abundance_cap_after_mixing");
    if(cap_after_mixing!=0 && cap_after_mixing!=1)
      throw std::invalid_argument("abundance_cap_after_mixing must be 0 or 1");
    const double accelerate_coupling=optional_number("coupling_acceleration");
    if(accelerate_coupling!=0 && accelerate_coupling!=1)
      throw std::invalid_argument("coupling_acceleration must be zero or one");
    const double coupling_stop=optional_number("coupling_stop_tolerance");
    const double verify_coupling=optional_number("verify_coupling_candidate");
    if(verify_coupling!=0 && verify_coupling!=1)
      throw std::invalid_argument("verify_coupling_candidate must be zero or one");
    const double coupling_iterations=optional_number("maximum_coupling_iterations");
    if(!std::isfinite(coupling_iterations) || coupling_iterations<0 || coupling_iterations>200
        || std::floor(coupling_iterations)!=coupling_iterations)
      throw std::invalid_argument("maximum_coupling_iterations must be an integer in [0,200]");
    const double richardson=optional_number("richardson_extrapolation");
    if(richardson!=0 && richardson!=1)throw std::invalid_argument("richardson_extrapolation must be 0 or 1");
    const double material_heat=optional_number("material_heat_tolerance");
    const double verification_residual=optional_number("verification_residual_tolerance");
    const double verification_correction=optional_number("verification_correction_tolerance");
    const double inner_residual=optional_number("structure_inner_residual_tolerance");
    const double inner_correction=optional_number("structure_inner_correction_tolerance");
    const double structure_balance=optional_number("structure_luminosity_balance_tolerance");
    const auto correction_scale=cfg.values.contains("structure_luminosity_correction_scale")
        ?cfg.get("structure_luminosity_correction_scale"):"local";
    if(correction_scale!="local" && correction_scale!="surface")
      throw std::invalid_argument("structure_luminosity_correction_scale must be local or surface");
    const auto luminosity_scale=cfg.values.contains("structure_luminosity_scale")
        ?cfg.get("structure_luminosity_scale"):"local";
    if(luminosity_scale!="local" && luminosity_scale!="surface")
      throw std::invalid_argument("structure_luminosity_scale must be local or surface");
    const double phase_energy_coordinate=optional_number("structure_phase_energy_coordinate");
    if(phase_energy_coordinate!=0 && phase_energy_coordinate!=1)
      throw std::invalid_argument("structure_phase_energy_coordinate must be 0 or 1");
    const double phase_kink_chop=optional_number("structure_phase_kink_chop");
    if((phase_kink_chop!=0 && phase_kink_chop!=1 && phase_kink_chop!=2) || (phase_kink_chop>=1 && phase_energy_coordinate!=1))
      throw std::invalid_argument("structure_phase_kink_chop must be 0, 1 or 2 and requires the phase energy coordinate");
    const double luminosity_correction=optional_number("structure_luminosity_correction_tolerance");
    if(!std::isfinite(luminosity_correction) || luminosity_correction<0 || luminosity_correction>.25*structure_tolerance)
      throw std::invalid_argument("luminosity correction budget must stay below one quarter of time accuracy");
    if(!std::isfinite(structure_balance) || structure_balance<0 || structure_balance>2e-5)
      throw std::invalid_argument("structure luminosity tolerance must not exceed the interval energy audit");
    if(!std::isfinite(inner_residual) || inner_residual<0 || inner_residual>(ion_mixture_phase_cold_interface?.05:1e-2)*structure_tolerance
        || !std::isfinite(inner_correction) || inner_correction<0 || inner_correction>1e-1*structure_tolerance)
      throw std::invalid_argument("inner structure tolerance must remain below time accuracy");
    for(double t:{coupling_stop,material_heat,verification_residual,verification_correction})
      if(!std::isfinite(t) || t<0)throw std::invalid_argument("invalid coupling or verification tolerance");
    // Explicit numerical budgets remain below the time targets. The cold
    // cooling control supports a 1% composition, 10% transported-heat and
    // 5% final-residual share; inner solves and conservation checks are separate.
    // Omitted settings retain their existing defaults.
    if(coupling_stop>1e-2*species_tolerance || material_heat>1e-1*energy_tolerance
        || verification_residual>5e-2*structure_tolerance || verification_correction>(ion_mixture_phase_cold_interface?3.:.1)*structure_tolerance)
      throw std::invalid_argument("coupling or verification tolerance must remain below time accuracy");
    for(double r:{eos_radius,buoyancy_spacing,screening_spacing})
      if(!std::isfinite(r) || r<0 || r>1e-4)throw std::invalid_argument("response reuse radius must lie in [0,1e-4]");
    if(verify_responses!=0 && verify_responses!=1)throw std::invalid_argument("verify_response_reuse must be zero or one");
    const auto transport_selection=cfg.values.contains("transport")?cfg.get("transport"):"whole_convective";
    if(transport_selection!="whole_convective" && transport_selection!="screened_core")
      throw std::invalid_argument("unknown lifetime transport selection");
    const bool screened_core=transport_selection=="screened_core";
    if(local_species>0 && !screened_core)
      throw std::invalid_argument("metal_species_local_tolerance requires screened_core transport");
    const double trace_hydrogen=cfg.values.contains("trace_hydrogen_diffusion_limit")
        ?cfg.number("trace_hydrogen_diffusion_limit"):0;
    if((trace_hydrogen!=0 && trace_hydrogen!=1) || (trace_hydrogen==1 && !screened_core))
      throw std::invalid_argument("trace_hydrogen_diffusion_limit requires zero or one and screened_core transport");
    const auto fingering=cfg.values.contains("fingering")?cfg.get("fingering"):"none";
    if((fingering!="none" && fingering!="brown_two_composition") || (fingering=="brown_two_composition" && !screened_core))
      throw std::invalid_argument("fingering must be none or brown_two_composition; mixing requires screened_core transport");
    const auto fingering_jacobian=cfg.values.contains("fingering_jacobian")?cfg.get("fingering_jacobian"):"full";
    const double fingering_jacobian_reuse=optional_number("fingering_jacobian_reuse");
    const double fingering_lagged=optional_number("fingering_lagged");
    const double trace_exchange_cutoff=optional_number("microscopic_trace_exchange_cutoff");
    if(!(trace_exchange_cutoff>=0 && trace_exchange_cutoff<=1e-5))throw std::invalid_argument("microscopic_trace_exchange_cutoff must lie in [0,1e-5]");
    ScreenedMetalMicroscopicTransport::trace_exchange_cutoff=trace_exchange_cutoff;
    if(fingering_lagged!=0 && fingering_lagged!=1)throw std::invalid_argument("fingering_lagged must be 0 or 1");
    if(!(fingering_jacobian_reuse>=0 && fingering_jacobian_reuse<=.1))
      throw std::invalid_argument("fingering_jacobian_reuse must lie in [0,0.1]");
    if((fingering_jacobian!="full" && fingering_jacobian!="frozen_coefficients")
        || (fingering_jacobian!="full" && fingering!="brown_two_composition"))
      throw std::invalid_argument("fingering_jacobian must be full or frozen_coefficients; the latter requires brown_two_composition");
    if(fingering_jacobian_reuse>0 && (fingering!="brown_two_composition" || fingering_jacobian!="full"))
      throw std::invalid_argument("fingering_jacobian_reuse requires brown_two_composition with the full Jacobian");
    const double fingering_trace_limit=cfg.values.contains("fingering_trace_abundance_limit")
        ?cfg.number("fingering_trace_abundance_limit"):0;
    if(!(fingering_trace_limit>=0 && fingering_trace_limit<=1e-8)
        || (fingering_trace_limit>0 && fingering!="brown_two_composition"))
      throw std::invalid_argument("fingering trace limit requires brown mixing and a value in [0,1e-8]");
    const double warm_thermohaline=cfg.values.contains("fingering_warm_thermohaline")?cfg.number("fingering_warm_thermohaline"):0;
    const auto fingering_pattern=cfg.values.contains("fingering_pattern_metal_mixture")?
        cfg.get("fingering_pattern_metal_mixture"):"off";
    if((fingering_pattern!="off" && fingering_pattern!="on") ||
        (fingering_pattern=="on" && fingering!="brown_two_composition"))
      throw std::invalid_argument("fingering_pattern_metal_mixture must be off or on; on requires brown_two_composition");
    if(!(warm_thermohaline>=0 && warm_thermohaline<=1e4) || (warm_thermohaline>0 && fingering!="brown_two_composition"))
      throw std::invalid_argument("fingering_warm_thermohaline requires brown mixing and an efficiency in [0,1e4]");
    const auto oscillation_selection=cfg.values.contains("fingering_oscillation")?cfg.get("fingering_oscillation"):"reject";
    OscillatoryMixing oscillatory=OscillatoryMixing::reject;
    if(oscillation_selection=="growth_squared")oscillatory=OscillatoryMixing::growth_squared;
    else if(oscillation_selection=="growth_frequency")oscillatory=OscillatoryMixing::growth_frequency;
    else if(oscillation_selection!="reject")throw std::invalid_argument("unknown fingering_oscillation model");
    if(oscillatory!=OscillatoryMixing::reject && fingering!="brown_two_composition")
      throw std::invalid_argument("fingering_oscillation requires brown_two_composition");
    const double viscosity_hold=cfg.values.contains("fingering_viscosity_gamma_hold")?cfg.number("fingering_viscosity_gamma_hold"):0;
    const double viscosity_scale=cfg.values.contains("fingering_viscosity_scale")?cfg.number("fingering_viscosity_scale"):1;
    if((viscosity_hold!=0 && viscosity_hold!=1) || !(viscosity_scale>=.1 && viscosity_scale<=10)
        || ((viscosity_hold!=0 || viscosity_scale!=1) && fingering!="brown_two_composition"))
      throw std::invalid_argument("fingering viscosity options require brown_two_composition; hold 0 or 1, scale 0.1-10");
    const auto mixing_selection=cfg.values.contains("convective_mixing")?cfg.get("convective_mixing"):"instantaneous";
    ConvectiveMixing mixing_mode=ConvectiveMixing::instantaneous;
    if(mixing_selection=="finite_implicit")mixing_mode=ConvectiveMixing::finite_implicit;
    else if(mixing_selection=="finite_lagged")mixing_mode=ConvectiveMixing::finite_lagged;
    else if(mixing_selection!="instantaneous")throw std::invalid_argument("unknown convective mixing selection");
    const double instantaneous_below=cfg.values.contains("instantaneous_mixing_below_T_K")
        ?cfg.number("instantaneous_mixing_below_T_K"):0;
    const double central_T_drop=cfg.values.contains("central_mixing_temperature_drop")?cfg.number("central_mixing_temperature_drop"):0;
    if(!(central_T_drop==0 || (central_T_drop>0 && central_T_drop<=1e-3)) || (central_T_drop>0 && mixing_mode==ConvectiveMixing::instantaneous))
      throw std::invalid_argument("central_mixing_temperature_drop must be 0 or in (0,1e-3] (finite convection only)");
    const double central_q=cfg.values.contains("central_mixing_maximum_mass_fraction")?cfg.number("central_mixing_maximum_mass_fraction"):1e-6;
    const double restart_homogenize_setting=cfg.values.contains("restart_homogenize_instantaneous")?cfg.number("restart_homogenize_instantaneous"):0;
    if(restart_homogenize_setting!=0 && restart_homogenize_setting!=1)
      throw std::invalid_argument("restart_homogenize_instantaneous must be 0 or 1");
    const bool restart_homogenize=restart_homogenize_setting==1 && !restart.empty();
    const double restart_homogenize_mass=cfg.values.contains("restart_homogenize_maximum_mass_fraction")?cfg.number("restart_homogenize_maximum_mass_fraction"):1e-4;
    const double restart_homogenize_abundance=cfg.values.contains("restart_homogenize_maximum_abundance_change")?cfg.number("restart_homogenize_maximum_abundance_change"):.01;
    if(!(restart_homogenize_mass>0 && restart_homogenize_mass<=1e-2) || !(restart_homogenize_abundance>0 && restart_homogenize_abundance<=.05))
      throw std::invalid_argument("restart homogenization bounds must lie in (0,0.01] mass and (0,0.05] abundance");
    const double post_group_setting=cfg.values.contains("post_group_instantaneous_mixing")?cfg.number("post_group_instantaneous_mixing"):0;
    if(post_group_setting!=0 && post_group_setting!=1)throw std::invalid_argument("post_group_instantaneous_mixing must be 0 or 1");
    const bool post_group_mixing=post_group_setting==1;
    const double post_group_mass=cfg.values.contains("post_group_mixing_maximum_mass_fraction")?cfg.number("post_group_mixing_maximum_mass_fraction"):1e-4;
    const double post_group_abundance=cfg.values.contains("post_group_mixing_maximum_abundance_change")?cfg.number("post_group_mixing_maximum_abundance_change"):.01;
    // The energy-conserving completion can test a growing physical convective
    // region beyond the old unaudited post-update mass cap. Its thermal,
    // abundance and timestep checks still bound the split approximation.
    const double post_group_mass_limit=group_mixed_energy?1e-3:1e-4;
    if(group_thermal_energy && post_group_mixing)
      throw std::invalid_argument("thermal group completion requires post_group_instantaneous_mixing 0; bulk face rates must remain unchanged");
    if(!(post_group_mass>0 && post_group_mass<=post_group_mass_limit)
        || !(post_group_abundance>0 && post_group_abundance<=.03))
      throw std::invalid_argument("post-group mixing mass exceeds its selected completion limit, or abundance bound is outside (0,0.03]");
    if(!(central_q>0 && central_q<=1e-4))throw std::invalid_argument("central_mixing_maximum_mass_fraction must be in (0,1e-4]");
    const double reversal_hold=cfg.values.contains("boundary_reversal_hold")?cfg.number("boundary_reversal_hold"):0;
    if(!(reversal_hold>=0 && reversal_hold<=10 && std::floor(reversal_hold)==reversal_hold)
        || (reversal_hold>0 && mixing_mode==ConvectiveMixing::instantaneous))
      throw std::invalid_argument("boundary_reversal_hold must be an integer in [0,10] (finite convection only)");
    const double hold_margin=cfg.values.contains("boundary_hold_margin")?cfg.number("boundary_hold_margin"):.03;
    const double hold_faces=cfg.values.contains("boundary_hold_maximum_faces")?cfg.number("boundary_hold_maximum_faces"):1;
    const double hold_mixed=cfg.values.contains("boundary_hold_mixed")?cfg.number("boundary_hold_mixed"):0;
    if(!(hold_mixed==0 || hold_mixed==1) || (hold_mixed==1 && reversal_hold==0))
      throw std::invalid_argument("boundary_hold_mixed must be 0 or 1 and requires boundary_reversal_hold");
    if(!(hold_margin>0 && hold_margin<=.1) || !(hold_faces>=1 && hold_faces<=8 && std::floor(hold_faces)==hold_faces))
      throw std::invalid_argument("boundary_hold_margin must be in (0,0.1] and boundary_hold_maximum_faces an integer in [1,8]");
    const double species_balance=cfg.values.contains("species_integrated_balance_tolerance")?cfg.number("species_integrated_balance_tolerance"):0;
    if(!(species_balance==0 || (species_balance>=1e-14 && species_balance<=1e-8)))
      throw std::invalid_argument("species_integrated_balance_tolerance must be 0 or in [1e-14,1e-8]");
    const auto finite_partition=cfg.values.contains("finite_convection_partition")?cfg.get("finite_convection_partition"):"full";
    if((finite_partition!="full" && finite_partition!="instantaneous")
        || (finite_partition!="full" && mixing_mode==ConvectiveMixing::instantaneous))
      throw std::invalid_argument("finite_convection_partition must be full or instantaneous (finite convection only)");
    if(instantaneous_below<0 || (mixing_mode==ConvectiveMixing::instantaneous && instantaneous_below!=0)
        || (mixing_mode!=ConvectiveMixing::instantaneous && !screened_core))
      throw std::invalid_argument("finite convection requires screened-core transport and a nonnegative mixing temperature");
    const double heat_lower=screened_core && cfg.values.contains("screened_heat_lower_T_K")
        ?cfg.number("screened_heat_lower_T_K"):minimum_temperature;
    const double heat_upper=screened_core?cfg.number("screened_heat_upper_T_K"):minimum_temperature;
    const double mixing_gradient=screened_core?cfg.number("maximum_relative_mixing_gradient"):0;
    if(screened_core && (!(heat_upper>heat_lower && heat_lower>=minimum_temperature)
        || !(mixing_gradient>0 && mixing_gradient<=.01)))
      throw std::invalid_argument("invalid screened-core heat overlap or mixing approximation");
    const auto atmosphere_metals=cfg.values.contains("atmosphere_metals")?cfg.get("atmosphere_metals"):"strict";
    const double atmosphere_delta_Z=cfg.values.contains("atmosphere_maximum_delta_Z")
        ?cfg.number("atmosphere_maximum_delta_Z"):0;
    fs::path metal_atmosphere_path;
    double metal_join_low=0,metal_join_high=0;
    if(cfg.values.contains("atmosphere_metal_chain")) {
      metal_atmosphere_path=path("atmosphere_metal_chain");
      metal_join_low=cfg.number("atmosphere_metal_join_low");
      metal_join_high=cfg.number("atmosphere_metal_join_high");
      if(main_atmosphere_path.empty() || atmosphere_metals!="bounded_fixed_Z" ||
          !(metal_join_low>=0 && metal_join_high>metal_join_low && metal_join_high<1))
        throw std::invalid_argument("metal-dependent atmosphere requires a bounded reference and ordered overlap");
    }
    fs::path hydrogen_atmosphere_path;
    if(cfg.values.contains("atmosphere_hydrogen_interval"))hydrogen_atmosphere_path=path("atmosphere_hydrogen_interval");
    fs::path hydrogen_envelope_path;
    if(cfg.values.contains("atmosphere_hydrogen_envelope"))hydrogen_envelope_path=path("atmosphere_hydrogen_envelope");
    fs::path envelope_map_path;
    if(cfg.values.contains("envelope_map"))envelope_map_path=path("envelope_map");
    std::unique_ptr<EnvelopeMapAtmosphere> deep_envelope;
    if(!envelope_map_path.empty()) {
      deep_envelope=std::make_unique<EnvelopeMapAtmosphere>(envelope_map_path.string());
      if(deep_envelope->total_mass()!=mass)
        throw std::invalid_argument("envelope map requires a matching total stellar mass");
    }
    fs::path envelope_source_path;
    if(cfg.values.contains("envelope_source"))envelope_source_path=path("envelope_source");
    const auto envelope_eos=cfg.values.contains("envelope_eos")?cfg.get("envelope_eos"):"";
    if(!envelope_eos.empty() && ((envelope_eos!="interior" && envelope_eos!="gibbs_hhe") || !envelope_source_path.empty()))
      throw std::invalid_argument("envelope EOS must be interior or gibbs_hhe, without a separate layer source");
    const double quantum_band=cfg.values.contains("envelope_quantum_band_low")?cfg.number("envelope_quantum_band_low"):6e13;
    if(!(quantum_band>=1e12&&quantum_band<=6e13))throw std::invalid_argument("envelope_quantum_band_low must lie in [1e12,6e13]");
    envelope_quantum_band_low=quantum_band;
    const double cold_h2_layer=optional_number("envelope_cold_h2_layer");
    if(cold_h2_layer!=0 && cold_h2_layer!=1)throw std::invalid_argument("envelope_cold_h2_layer must be 0 or 1");
    envelope_cold_h2_layer=cold_h2_layer==1;
    const double cold_h2_ks=cfg.values.contains("envelope_cold_h2_solid_conductivity")?cfg.number("envelope_cold_h2_solid_conductivity"):1e5;
    const double cold_h2_fk=cfg.values.contains("envelope_cold_h2_opacity_scale")?cfg.number("envelope_cold_h2_opacity_scale"):1.;
    cold_h2_solid_conductivity=cold_h2_ks;cold_h2_opacity_scale=cold_h2_fk;
    const double cold_h2_rho=cfg.values.contains("envelope_cold_h2_density")?cfg.number("envelope_cold_h2_density"):0.;
    if(cold_h2_rho!=0 && cold_h2_rho!=1)throw std::invalid_argument("envelope_cold_h2_density must be 0 or 1");
    envelope_cold_h2_density=cold_h2_rho==1;
    const double cold_h2_slack=cfg.values.contains("envelope_cold_h2_slack")?cfg.number("envelope_cold_h2_slack"):0.;
    if(cold_h2_slack!=0 && cold_h2_slack!=1)throw std::invalid_argument("envelope_cold_h2_slack must be 0 or 1");
    envelope_cold_h2_slack=cold_h2_slack==1;
    cold_h2_fluid_conductivity_scale=cfg.values.contains("envelope_cold_h2_fluid_conductivity_scale")?cfg.number("envelope_cold_h2_fluid_conductivity_scale"):1.;
    if(!(cold_h2_fluid_conductivity_scale>=.1 && cold_h2_fluid_conductivity_scale<=10))throw std::invalid_argument("envelope_cold_h2_fluid_conductivity_scale must lie in [0.1,10]");
    cold_h2_grad_ad=cfg.values.contains("envelope_cold_h2_grad_ad")?cfg.number("envelope_cold_h2_grad_ad"):.27;
    if(!(cold_h2_grad_ad>=.15 && cold_h2_grad_ad<=.45))throw std::invalid_argument("envelope_cold_h2_grad_ad must lie in [0.15,0.45]");
    const double gadp=cfg.values.contains("envelope_cold_h2_grad_ad_pressure")?cfg.number("envelope_cold_h2_grad_ad_pressure"):0.;
    if(gadp!=0 && gadp!=1)throw std::invalid_argument("envelope_cold_h2_grad_ad_pressure must be 0 or 1");
    cold_h2_grad_ad_pressure=gadp==1;
    const double fbr=cfg.values.contains("envelope_cold_h2_fluid_bridgman")?cfg.number("envelope_cold_h2_fluid_bridgman"):0.;
    if(fbr!=0 && fbr!=1)throw std::invalid_argument("envelope_cold_h2_fluid_bridgman must be 0 or 1");
    cold_h2_fluid_bridgman=fbr==1;
    const auto cold_envelope=cfg.values.contains("envelope_cold_hydrogen")?
        cfg.get("envelope_cold_hydrogen"):"none";
    if(cold_envelope!="none" && cold_envelope!="quantum")
      throw std::invalid_argument("envelope_cold_hydrogen must be none or quantum");
    if(cold_envelope!="none" && envelope_eos!="gibbs_hhe")
      throw std::invalid_argument("envelope_cold_hydrogen requires gibbs_hhe");
    GibbsEnvelope::Files gibbs_files;
    gibbs_files.cold_hydrogen_extension=cold_envelope=="quantum";
    if(envelope_eos=="gibbs_hhe") {
      gibbs_files.hydrogen=path("envelope_gibbs_hydrogen").string();
      gibbs_files.helium=path("envelope_gibbs_helium").string();
      gibbs_files.hydrogen_warm=path("envelope_gibbs_hydrogen_warm").string();
      gibbs_files.helium_warm=path("envelope_gibbs_helium_warm").string();
      gibbs_files.hydrogen_low_join=cfg.values.contains("envelope_gibbs_hydrogen_low_join_K")?cfg.number("envelope_gibbs_hydrogen_low_join_K"):0;
      gibbs_files.helium_low_join=cfg.values.contains("envelope_gibbs_helium_low_join_K")?cfg.number("envelope_gibbs_helium_low_join_K"):0;
    }
    const auto envelope_exact_reuse=cfg.values.contains("envelope_exact_reuse")?cfg.number("envelope_exact_reuse"):0.;
    if(envelope_exact_reuse!=0 && envelope_exact_reuse!=1)throw std::invalid_argument("envelope_exact_reuse must be zero or one");
    const double envelope_integration_tolerance=cfg.values.contains("envelope_integration_tolerance")
        ?cfg.number("envelope_integration_tolerance"):(envelope_eos=="gibbs_hhe"?1e-7:0.);
    if(envelope_integration_tolerance<0 || envelope_integration_tolerance>1e-3
        || (envelope_eos=="gibbs_hhe" && envelope_integration_tolerance==0))
      throw std::invalid_argument("invalid envelope integration tolerance");
    const auto envelope_integration_method=cfg.values.contains("envelope_integration_method")
        ?cfg.get("envelope_integration_method"):"backward_euler";
    if((envelope_integration_method!="backward_euler" && envelope_integration_method!="sdirk2"
        && envelope_integration_method!="rk4" && envelope_integration_method!="automatic")
        || (envelope_integration_method!="backward_euler" && envelope_integration_tolerance==0))
      throw std::invalid_argument("invalid envelope integration method or missing positive tolerance");
    const auto envelope_metals=cfg.values.contains("envelope_metals")?cfg.get("envelope_metals"):"reject";
    if((envelope_metals!="reject" && envelope_metals!="neutral" && envelope_metals!="ionized")
        || (envelope_metals!="reject" && envelope_source_path.empty() && envelope_eos!="gibbs_hhe"))
      throw std::invalid_argument("invalid envelope metal approximation");
    const bool direct_envelope=!envelope_source_path.empty() || !envelope_eos.empty();
    if(envelope_base_floor!=1e4 && !direct_envelope)
      throw std::invalid_argument("envelope_minimum_base_T_K requires an integrated envelope");
    if(!direct_envelope && envelope_integration_tolerance!=0)throw std::invalid_argument("integration tolerance requires an integrated envelope");
    const double envelope_fraction=cfg.values.contains("envelope_mass_fraction")?cfg.number("envelope_mass_fraction"):0;
    const bool envelope_thermal_signed=optional_number("envelope_thermal_signed")==1;
    const double envelope_thermal_limit=cfg.values.contains("envelope_thermal_fraction_limit")
        ?cfg.number("envelope_thermal_fraction_limit"):.001;
    if(!(std::isfinite(envelope_thermal_limit) && envelope_thermal_limit>0
        && (envelope_thermal_signed?envelope_thermal_limit<=.6:envelope_thermal_limit<=.01)
        && (!direct_envelope || envelope_thermal_signed || envelope_thermal_limit<=energy_tolerance))
        || (!direct_envelope && envelope_thermal_limit!=.001))
      throw std::invalid_argument("envelope thermal fraction limit requires a native envelope and must not exceed the energy tolerance or 0.01");
    if(direct_envelope && (deep_envelope
        || !(envelope_fraction>0 && envelope_fraction<=.01)))
      throw std::invalid_argument("native envelope requires mass fraction in (0,0.01] and no envelope map");
    if(!direct_envelope && envelope_fraction!=0)
      throw std::invalid_argument("envelope mass fraction requires a source or the interior EOS");
    const double selected_envelope_mass=deep_envelope?deep_envelope->envelope_mass():mass*envelope_fraction;
    if((atmosphere_metals!="strict" && atmosphere_metals!="bounded_fixed_Z") ||
        (atmosphere_metals=="strict"?atmosphere_delta_Z!=0:atmosphere_delta_Z<=0))
      throw std::invalid_argument("invalid atmosphere metal approximation selection");
    const std::string v2_hot_block_path=cfg.values.contains("atmosphere_v2_hot_block")?path("atmosphere_v2_hot_block").string():std::string();
    if(!cfg.values.empty())throw std::invalid_argument("unknown lifetime setting: "+cfg.values.begin()->first);
    if(!(mass>0 && radius>0 && teff>0 && entropy_loss>0 && dt>0 && maximum_dt>=dt && minimum_temperature>0
        && count>=128 && count<=8192 && std::floor(count)==count && threads>=1 && threads<=16 && std::floor(threads)==threads
        && structure_tolerance>0 && structure_tolerance<=.01 && species_tolerance>0 && species_tolerance<=.002
        && energy_tolerance>0 && energy_tolerance<=.01 && abundance_tolerance>0 && abundance_tolerance<=1e-8
        && inventory_tolerance>0 && inventory_tolerance<=std::min(1e-10,1e-6*species_tolerance)))
      throw std::invalid_argument("lifetime physical or accuracy setting out of range");
    const auto points=static_cast<std::size_t>(count);
    Composition initial;initial.basis=AbundanceBasis::baryon_mass;initial.metal_inventory=MetalInventory::gs98;
    std::ifstream input(composition_path);for(auto& x:initial.X)x=read_representable_double(input);
    std::string extra;if(input>>extra || std::abs(initial.sum()-1)>2e-12 || initial[Species::H2]<=0)
      throw std::invalid_argument("initial composition must be normalized and include primordial D");
    for(double x:initial.X)if(x<0)throw std::invalid_argument("negative initial abundance");
    initial.cn_molality=initial_gs98_cn(initial);initial=explicit_cn_material(initial);

    RuntimeIdentity identity;identity.file("executable",argv[0]);
    if(electron_pair_model=="degenerate_limit")
      identity.values["transport.electron_pairs"]="degenerate_limit.eta512_1024.q40_80.eta_max65536.v1";
    if(envelope_exact_reuse==1)identity.number("solver.envelope_exact_reuse",1);
    if(ionized_interior)
      identity.values["conduction.envelope"]=conduction_envelope=="ionized"
          ?"fully_ionized_source.v1":"molecular_H.baryon_mass.bounded100_2000K.rho18_20.v5";
    if(conduction_envelope=="molecular_hydrogen")
      identity.number("conduction.molecular_scale",molecular_conduction_scale);
    if(deep_envelope) {
      identity.file("atmosphere.envelope_map",envelope_map_path);
      identity.number("atmosphere.envelope_mass",deep_envelope->envelope_mass());
      identity.values["atmosphere.envelope_thermal"]="base_state_reservoir.v1";
    }
    if(direct_envelope) {
      identity.values["atmosphere.envelope_composition"]="convective_or_trace_pure_h.v1";
      if(envelope_metals!="reject")identity.values["atmosphere.envelope_metals"]=envelope_metals+".additive_volume.v1";
      if(!envelope_source_path.empty())identity.file("atmosphere.envelope_source",envelope_source_path);
      else if(envelope_eos=="gibbs_hhe") {
        identity.values["atmosphere.envelope_eos"]="gibbs_hhe.additive.isotopes.gs98.v2";
        if(gibbs_files.cold_hydrogen_extension)
          identity.values["atmosphere.envelope_cold_hydrogen"]="BC22.X999.P6e13_1.1e14.T4000.rho3_200.match30000.lowT600P6e9.v2";
        if(quantum_band!=6e13)identity.number("atmosphere.envelope_quantum_band_low",quantum_band);
        if(cold_h2_layer==1){identity.values["atmosphere.envelope_cold_h2_layer"]="surface_model_gradient.v2";identity.number("atmosphere.envelope_cold_h2_solid_conductivity",cold_h2_ks);identity.number("atmosphere.envelope_cold_h2_opacity_scale",cold_h2_fk);if(envelope_cold_h2_density)identity.values["atmosphere.envelope_cold_h2_density"]="loubeyre_fit_join1e12_3e12.v1";if(envelope_cold_h2_slack)identity.values["atmosphere.envelope_cold_h2_conductivity"]="slack_vinet_loubeyre96.v1";if(cold_h2_fluid_conductivity_scale!=1.)identity.number("atmosphere.envelope_cold_h2_fluid_conductivity_scale",cold_h2_fluid_conductivity_scale);if(cold_h2_grad_ad!=.27)identity.number("atmosphere.envelope_cold_h2_grad_ad",cold_h2_grad_ad);if(cold_h2_grad_ad_pressure)identity.values["atmosphere.envelope_cold_h2_grad_ad"]="vinet_mie_gruneisen_027_040_lnP1e9_3e10.v1";if(cold_h2_fluid_bridgman)identity.values["atmosphere.envelope_cold_h2_fluid_conductivity"]="bridgman_vinet_C0.86_liquid_calibrated.v1";}
        identity.file("atmosphere.envelope_gibbs_hydrogen",gibbs_files.hydrogen);
        identity.file("atmosphere.envelope_gibbs_helium",gibbs_files.helium);
        identity.file("atmosphere.envelope_gibbs_hydrogen_warm",gibbs_files.hydrogen_warm);
        if(gibbs_files.hydrogen_low_join>0 || gibbs_files.helium_low_join>0) {
          identity.values["atmosphere.envelope_gibbs_low_temperature"]="ideal_plus_Ke-x_L_xM_excess.C2.T300.P3e9.v1";
          identity.number("atmosphere.envelope_gibbs_hydrogen_low_join",gibbs_files.hydrogen_low_join);
          identity.number("atmosphere.envelope_gibbs_helium_low_join",gibbs_files.helium_low_join);
        }
        identity.file("atmosphere.envelope_gibbs_helium_warm",gibbs_files.helium_warm);
      }else identity.values["atmosphere.envelope_eos"]="interior.v1";
      if(envelope_integration_tolerance>0) {
        identity.values["atmosphere.envelope_integration"]=envelope_integration_method=="automatic"
            ?"automatic.rk4_cap3000.sdirk2_on_stiffness.v1":envelope_integration_method=="rk4"
            ?"rk4.checked.v1":envelope_integration_method=="sdirk2"
              ?"sdirk2.checked.v1":"implicit.checked.v1";
        identity.number("atmosphere.envelope_integration_tolerance",envelope_integration_tolerance);
      }
      identity.number("atmosphere.envelope_mass",selected_envelope_mass);
      identity.values["atmosphere.envelope_thermal"]="base_state_reservoir.v1";
      identity.number("atmosphere.envelope_lnP_steps",20);
    }
    identity.values["opacity.composition_extension"]=opacity_extension?"hydrogen_share.linear_Z.source_log_X.v1":"none";
    if(!cold_opacity_path.empty()) {
      identity.file("opacity.cold_dense.table",cold_opacity_path);
      identity.values["opacity.cold_dense"]="computed_baryonic_gas.C2_logR_T_trace_Z.atomic_return.v6";
      identity.number("opacity.cold_dense_scale",cold_opacity_scale);
    }
    if(envelope_opacity==1) {
      identity.values["opacity.conductive_envelope"]=ionized_interior
          ?"hydrogen_density_continuation.logR_overlap.pressure_ionized_HHe.denseHe50.pureH30.margin4.v19":"hydrogen_density_continuation.margin4.v7";
      identity.number("opacity.conductive_envelope_scale",envelope_opacity_scale);
      if(envelope_opacity_uncertainty!=.001)
        identity.number("opacity.conductive_envelope_uncertainty",envelope_opacity_uncertainty);
    }
    if(plasma_cutoff==1) {
      identity.values["opacity.plasma_cutoff"]="grey_rosseland.HHe_wigner_seitz_.62_.51.x40_50.cap600.v1";
      identity.number("opacity.plasma_cutoff_base",plasma_cutoff_base);
    }
    if(conductive_opacity==1) {
      identity.values["opacity.conductive_interior"]=ionized_interior
          ?"source_slope.fixed_density_overlap.ionized_cold.margin4.v3":"source_slope.fixed_density_overlap.margin4.v5";
      identity.number("opacity.conductive_transport_uncertainty_limit",conductive_opacity_uncertainty);
      identity.number("opacity.conductive_scale",conductive_opacity_scale);
    }
    if(opacity_extension) {
      identity.family("opacity_hydrogen_response",opacity_extension->hydrogen_response,false);
      identity.number("opacity.minimum_Z",opacity_extension->minimum_Z);
      identity.number("opacity.maximum_Z",opacity_extension->maximum_Z);
      identity.number("opacity.maximum_X",opacity_extension->maximum_X);
      if(opacity_extension->dense_hydrogen_maximum_logR!=1.8)
        identity.number("opacity.dense_hydrogen_maximum_logR",opacity_extension->dense_hydrogen_maximum_logR);
      if(opacity_extension->dense_hydrogen_maximum_logT!=6.1)
        identity.number("opacity.dense_hydrogen_maximum_logT",opacity_extension->dense_hydrogen_maximum_logT);
    }
    identity.values["transport.selection"]=transport_selection;
    if(cold_helium_options && cold_helium_options->mixture_phase)
      identity.values["convection.solid_exclusion"]="selected_eos.endpoint_half.v1";
    if(trace_hydrogen==1)identity.values["transport.trace_hydrogen_diffusion_limit"]="trace64.material_heat.v1";
    if(fingering=="brown_two_composition")identity.values["transport.fingering"]=
        "brown_saturation.two_HHe_fields.CY05.DRB14.inward_heat.pressure_ionized.trace_stability.v11";
    if(fingering=="brown_two_composition" && cold_helium_options && cold_helium_options->mixture_phase)
      identity.values["transport.fingering_solid_exclusion"]="selected_eos.endpoint_half.v1";
    if(oscillatory!=OscillatoryMixing::reject)
      identity.values["transport.fingering_oscillation"]=oscillation_selection+".phase_response.v1";
    if(fingering_jacobian!="full")identity.values["solver.fingering_jacobian"]=fingering_jacobian+".v1";
    if(fingering_lagged==1)identity.values["transport.fingering_lagged"]="start_of_interval_conductance.v1";
    if(trace_exchange_cutoff>0)identity.number("transport.microscopic_trace_exchange_cutoff",trace_exchange_cutoff);
    if(fingering_jacobian_reuse>0)identity.number("solver.fingering_jacobian_reuse",fingering_jacobian_reuse);
    if(fingering_trace_limit>0)identity.number("transport.fingering_trace_abundance_limit",fingering_trace_limit);
    if(warm_thermohaline>0)identity.number("transport.fingering_warm_thermohaline",warm_thermohaline);
    if(fingering_pattern=="on")identity.values["transport.fingering_coefficients"]="fixed_pattern_metals.v1";
    if(viscosity_hold==1)identity.values["transport.fingering_viscosity_hold"]="ocp_gamma175_edge.raised_T.electron_and_ion.v1";
    if(viscosity_scale!=1)identity.number("transport.fingering_viscosity_scale",viscosity_scale);
    if(inner_residual>0)identity.number("solver.structure_inner_residual_tolerance",inner_residual);
    if(inner_correction>0)identity.number("solver.structure_inner_correction_tolerance",inner_correction);
    if(structure_balance>0)identity.number("solver.structure_luminosity_balance_tolerance",structure_balance);
    if(correction_scale=="surface")identity.values["solver.structure_luminosity_correction_scale"]="surface";
    if(luminosity_scale=="surface")identity.values["solver.structure_luminosity_scale"]="surface";
    if(phase_energy_coordinate==1)identity.number("solver.structure_phase_energy_coordinate",1);
    if(phase_kink_chop>=1)identity.number("solver.structure_phase_kink_chop",phase_kink_chop);
    if(luminosity_correction>0)identity.number("solver.structure_luminosity_correction_tolerance",luminosity_correction);
    if(mixing_mode!=ConvectiveMixing::instantaneous)
      identity.number("convection.instantaneous_mixing_below_T_K",instantaneous_below);
    if(finite_partition!="full")identity.values["convection.finite_partition_check"]="instantaneous_regions.v1";
    if(central_T_drop>0)identity.number("convection.central_mixing_temperature_drop",central_T_drop);
    if(post_group_mixing) {
      identity.values["convection.post_group_instantaneous_mixing"]="bounded.contiguous.same_bulk_composition.transactional.v1";
      identity.number("convection.post_group_mixing_maximum_mass_fraction",post_group_mass);
      identity.number("convection.post_group_mixing_maximum_abundance_change",post_group_abundance);
    }
    if(species_balance>0)identity.number("solver.species_integrated_balance_tolerance",species_balance);
    if(central_T_drop>0)identity.number("convection.central_mixing_maximum_mass_fraction",central_q);
    if(reversal_hold>0)identity.number("convection.boundary_reversal_hold",reversal_hold);
    if(reversal_hold>0)identity.number("convection.boundary_hold_margin",hold_margin);
    if(reversal_hold>0)identity.number("convection.boundary_hold_maximum_faces",hold_faces);
    if(hold_mixed==1)identity.number("convection.boundary_hold_mixed",hold_mixed);
    if(screened_core) {
      if(heat_lower!=minimum_temperature)
        identity.number("transport.screened_heat_lower_T_K",heat_lower);
      identity.number("transport.screened_heat_upper_T_K",heat_upper);
      identity.number("transport.maximum_relative_mixing_gradient",mixing_gradient);
    }
    identity.values["atmosphere.metals"]=atmosphere_metals;
    identity.number("atmosphere.maximum_delta_Z",atmosphere_delta_Z);
    if(!metal_atmosphere_path.empty()) {
      identity.metal_atmosphere_chain("atmosphere.metal_chain",metal_atmosphere_path);
      identity.number("atmosphere.metal_join_low",metal_join_low);
      identity.number("atmosphere.metal_join_high",metal_join_high);
    }
    if(!hydrogen_atmosphere_path.empty())
      identity.hydrogen_atmosphere_interval("atmosphere.hydrogen_interval",hydrogen_atmosphere_path);
    if(!hydrogen_envelope_path.empty())
      identity.hydrogen_envelope("atmosphere.hydrogen_envelope",hydrogen_envelope_path);
    identity.values["atmosphere.overlap"]=main_atmosphere_path.empty()?"none":"gravity_hydrogen.v1";
    if(!pressure_matched_path.empty()) {
      identity.file("atmosphere_pressure_matched",pressure_matched_path);
      identity.values["atmosphere.boundary"]="pressure_matched_depth.v1";
      if(!pressure_warm_path.empty()) {
        identity.file("atmosphere_pressure_matched_warm",pressure_warm_path);
        identity.number("atmosphere.pressure_join_low_K",pressure_join_low);
        identity.number("atmosphere.pressure_join_high_K",pressure_join_high);
        identity.values["atmosphere.pressure_overlap"]="quintic_logTeff.v1";
      }
    }
    if(!main_atmosphere_path.empty()) {
      identity.file("atmosphere_main_sequence",main_atmosphere_path);
      identity.number("atmosphere.join.log_g_low",atmosphere_join.log_g_low);
      identity.number("atmosphere.join.log_g_high",atmosphere_join.log_g_high);
      identity.number("atmosphere.join.hydrogen_low",atmosphere_join.hydrogen_low);
      identity.number("atmosphere.join.hydrogen_high",atmosphere_join.hydrogen_high);
    }
    for(const auto& [key,value]:std::map<std::string,double>{{"mass_g",mass},{"initial_radius_cm",radius},
        {"initial_Teff_K",teff},{"initial_entropy_loss",entropy_loss},{"points",count},
        {"screened_minimum_T_K",minimum_temperature},{"structure_tolerance",structure_tolerance},
        {"species_tolerance",species_tolerance},{"energy_tolerance",energy_tolerance},
        {"coupling_abundance_tolerance",abundance_tolerance},{"inventory_abundance_tolerance",inventory_tolerance}})
      identity.number("configuration."+key,value);
    if(cold_floor_T>0) {
      identity.values["transport.screened_cold_domain"]="classical_HHe_Z1e-8_noD.v1";
      identity.number("configuration.screened_cold_minimum_T_K",cold_floor_T);
      identity.number("configuration.screened_cold_minimum_density",cold_floor_rho);
    }
    if(trace_metal_cutoff>0) {
      identity.number("configuration.screened_trace_metal_cutoff",trace_metal_cutoff);
      identity.values["transport.cold_trace_metals"]="passive_below_cutoff.10_30kK.rho600.v1";
    }
    if(envelope_trace_cutoff>0) {
      identity.number("configuration.screened_envelope_trace_metal_cutoff",envelope_trace_cutoff);
      identity.values["transport.envelope_trace_metals"]="passive_below_cutoff.Xgt0.99.Tlt300kK.v1";
    }
    if(metal_flux=="exponential")
      identity.values["transport.screened_metal_flux"]="ideal_excess_exponential.v1";
    identity.number("solver.homogeneous_abundance_tolerance",std::min(1e-15,abundance_tolerance));
    if(inventory_energy!=1e-8)identity.number("solver.inventory_energy_tolerance",inventory_energy);
    identity.values["solver.luminosity_scale"]="local_mass_absolute_1e-8.v1";
    if(radioactive) {
      identity.number("radioactive.initial_inventory_scale",radioactive_inventory_scale(initial));
      identity.values["radioactive"]=RadioactiveHeating::identifier;
      identity.number("radioactive.electron_capture_rate_factor",radioactive_options.electron_capture_rate_factor);
      if(radioactive_options.proton_lifetime_years>0) {
        identity.number("radioactive.proton_lifetime_years",radioactive_options.proton_lifetime_years);
        identity.number("radioactive.proton_deposited_fraction",radioactive_options.proton_deposited_fraction);
      }
    }
    if(envelope_thermal_limit!=.001)
      identity.number("envelope.thermal_fraction_limit",envelope_thermal_limit);
    if(initial_D_heat_limit!=1e-4)
      identity.number("approximation.initial_deuterium_heat_limit",initial_D_heat_limit);
    if(conduction_low_T_spitzer==1)identity.number("approximation.conduction_low_T_spitzer",1);
    if(envelope_base_floor!=1e4)identity.number("approximation.envelope_minimum_base_T_K",envelope_base_floor);
    if(envelope_thermal_signed)identity.values["approximation.envelope_thermal_measure"]="first_law_base_state.v1";
    if(low_dense_max_logR>0) {
      identity.number("approximation.opacity_low_dense_bound_max_logR",low_dense_max_logR);
      identity.number("approximation.opacity_low_dense_bound_scale",low_dense_scale);
    }
    if(structure_prediction=="linear")identity.number("solver.structure_prediction",1);
    if(linearized_burning==1)identity.number("solver.linearized_burning",1);
    if(accelerate_coupling==1)identity.number("solver.coupling_acceleration",1);
    if(verify_coupling==1)identity.number("solver.verify_coupling_candidate",1);
    if(inexact_species==1)identity.number("solver.inexact_species_iterations",1);
    if(local_species>0)identity.number("solver.metal_species_local_tolerance",local_species);
    if(species_tolerance_scale>0)identity.number("solver.metal_species_tolerance_scale_years",species_tolerance_scale);
    if(species_stall>0)identity.number("solver.metal_species_stall_tolerance",species_stall);
    if(adaptive_damping==1)identity.values["solver.species_adaptive_damping"]="previous_times4.v1";
    if(abundance_cap!=.001)identity.number("solver.abundance_cap",abundance_cap);
    if(abundance_step_target>0)identity.number("solver.abundance_step_target",abundance_step_target);
    if(failure_fraction>0)identity.number("controller.convergence_failure_fraction",failure_fraction);
    if(failure_fraction>0)identity.number("controller.convergence_failure_memory_growth",failure_growth);
    if(failure_fraction>0 && quiet_steps>0) {
      identity.number("controller.convergence_failure_quiet_steps",quiet_steps);
      identity.number("controller.convergence_failure_quiet_error",quiet_error);
      identity.number("controller.convergence_failure_quiet_growth",quiet_growth);
    }
    if(target_sliver>0)identity.number("controller.target_sliver_fraction",target_sliver);
    if(relaxed_intervals>0) {
      identity.number("solver.relaxed_intervals",relaxed_intervals);
      identity.number("solver.relaxed_accuracy_factor",relaxed_factor);
      identity.values["solver.accuracy_cycle"]="checked_with_rapid_change_retry.v1";
    }
    if(collision_radius>0)identity.number("solver.collision_taylor_radius",collision_radius);
    if(eos_radius>0)identity.number("solver.eos_taylor_radius",eos_radius);
    if(buoyancy_spacing>0)identity.number("solver.buoyancy_reuse_spacing",buoyancy_spacing);
    if(screening_spacing>0)identity.number("solver.screening_reuse_spacing",screening_spacing);
    if(quantum_screening>0) {
      identity.values["nuclear.quantum_screening"]="svh.cd09_finite_zeta.v1";
      identity.number("nuclear.quantum_screening_zeta_max",quantum_screening);
    }
    if(dense_model!=DenseNuclearModel::none)
      identity.values["nuclear.dense_rate"]="y06."+dense_nuclear+".s0.zeta1_1.6.gamma120_200.v1";
      if(dense_rate_scale!=1.)identity.number("nuclear.dense_rate_scale",dense_rate_scale);
      if(dense_pairing>0){identity.number("nuclear.dense_pairing",dense_pairing);identity.values["nuclear.dense_pairing_form"]="one_plus_s_inv_y_minus_1.v2";}
    if(quantum_fuel_limit>0) {
      identity.values["nuclear.quantum_burning_omission"]="trace_H_D_He3.v1";
      identity.number("nuclear.quantum_burning_fuel_limit",quantum_fuel_limit);
    }
    for(const auto& [key,value]:std::map<std::string,double>{{"coupling_stop_tolerance",coupling_stop},
        {"maximum_coupling_iterations",coupling_iterations},
        {"material_heat_tolerance",material_heat},{"verification_residual_tolerance",verification_residual},
        {"verification_correction_tolerance",verification_correction}})
      if(value>0)identity.number("solver."+key,value);
    if(species_mobility_scale!=1)identity.number("transport.microscopic_mobility_scale",species_mobility_scale);
    if(solid_mobility>=0)identity.number("transport.solid_ion_mobility_fraction",solid_mobility);
    identity.family("eos",eos_path,true);
    if(helium_isotopes=="number_density")
      identity.values["eos.helium_isotopes"]=VariableMetalHelmholtzEos::isotope_mapping_identifier;
    if(ion_quantum=="liquid_bc22")
      identity.values["eos.ion_quantum"]="bc22.liquid.common_ne.linear_mixture.pureH35_theta4.solar50_nearsolar20_theta03.envelopeZ1e-4.full_expression.v16";
    if(cold_helium_options)identity.values["eos.cold_helium"]=cold_helium_options->mixture_phase?
        VariableMetalHelmholtzEos::cold_helium_phase_identifier:VariableMetalHelmholtzEos::cold_helium_identifier;
    if(cold_helium_options && cold_helium_options->enriched_core)
      identity.values["eos.enriched_core"]=cold_helium_options->separated_core_phase?
          "separated_pure_crystals.ideal_liquid.equal_pressure.fixed_CN.C3.T3e6_5e6.rho2e4_3e4.minT1e5.v2":
          "warm_liquid.C3.T3e6_5e6.rho3e4_3.5e4.minT8e5.v2";
    if(cold_helium_options && cold_helium_options->liquid_continuation_gamma>0.)
      identity.number("eos.metal_liquid_continuation_gamma",cold_helium_options->liquid_continuation_gamma);
    if(core_helium_impurity>0)identity.number("eos.core_helium_impurity",core_helium_impurity);
    if(core_helium_width>0)identity.number("eos.core_helium_width",core_helium_width);
    if(core_helium_tm_match>0)identity.number("eos.core_helium_tm_match",core_helium_tm_match);
    if(core_minimum_T<1e5)identity.number("eos.core_minimum_T",core_minimum_T);
    if(core_ion_spacing>0) {
      identity.values["eos.core_ion_reuse"]="cubic_potential.fixed_log_grid.v1";
      identity.number("eos.core_ion_spacing",core_ion_spacing);
    }
    if(core_electron_spacing>0) {
      identity.values["eos.core_electron_reuse"]="cubic_extra_potential.fixed_log_grid.v1";
      identity.number("eos.core_electron_spacing",core_electron_spacing);
    }
    if(cold_helium_options && cold_helium_options->dense_transition)
      identity.values["eos.dense_hhe_transition"]=VariableMetalHelmholtzEos::dense_transition_identifier;
    if(cold_helium_options && cold_helium_options->hydrogen_layer)
      identity.values["eos.hydrogen_layer"]=VariableMetalHelmholtzEos::hydrogen_layer_identifier;
    if(cold_helium_options && cold_helium_options->deep_solid)
      identity.values["eos.cold_helium_deep_solid"]=VariableMetalHelmholtzEos::deep_solid_identifier;
    if(cold_helium_options && cold_helium_options->reduced_hydrogen_anharmonic)
      identity.values["eos.hydrogen_crystal"]="bc22.A2cl_A3cl_zero.quantum_retained.v1";
    if(cold_helium_options && cold_helium_options->nonlinear_hhe_mixing)
      identity.values["eos.hhe_mixing"]="pc13.binary_classical.quantum_OCP.no_separation.v1";
    if(low_metal_interpolation=="quadratic")
      identity.values["eos.low_metal_interpolation"]="quadratic.C2_to_cubic.v1";
    if(low_metal_interpolation=="quadratic_local")
      identity.values["eos.low_metal_interpolation"]="quadratic_through_z2.C2_to_cubic_at_z3.v1";
    if(composition_slopes=="local_helium_side")
      identity.values["eos.composition_slopes"]=VariableMetalHelmholtzEos::local_slopes_identifier;
    if(!cold_eos_path.empty()){
      identity.file("eos.cold_potential",cold_eos_path);
      identity.values["eos.cold_model"]=VariableMetalHelmholtzEos::cold_model_identifier;
    }
    for(const auto& [role,p]:std::map<std::string,fs::path>{{"opacity_low",low_path},{"opacity_warm",warm_path},
        {"opacity_bridge",bridge_path},{"opacity_hot",hot_path}})identity.family(role,p,false);
    for(const auto& [role,p]:std::map<std::string,fs::path>{{"conduction",conduction_path},{"atmosphere",atmosphere_path},
        {"collisions",collision_path},{"composition",composition_path}})identity.file(role,p);
    if(cap_after_mixing==1)
      identity.values["solver.abundance_cap_reference"]="instantaneously_mixed_previous.v1";
    if(richardson==1) {
      identity.values["integrator"]="richardson.full_two_half.assessed.v4.zone_pressure";
      identity.number("integrator.residual_limit",1e-5);
      identity.number("integrator.energy_tolerance",.001);
    }
    if(hhe_phase=="equilibrium")identity.values["eos.hhe_equilibrium"]="matched_liquid.pc13.trace_metals.density1000_1100_5000_10000.v6";
    if(ultratrace_hydrogen!=1e-5)identity.number("eos.ultratrace_hydrogen",ultratrace_hydrogen);
    if(phase_liquid_gamma!=250)identity.number("eos.hhe_liquid_gamma_max",phase_liquid_gamma);
    if(warm_mixture==1)identity.values["eos.warm_liquid_mixture_coupling"]="Gamma_e_Z53_number_weighted.window130_140.v1";
    if(ionic_model=="pc13")identity.values["eos.ionic_model"]=pc13_ionic_identifier;
    if(crystal_quantum==1)identity.values["eos.crystal_quantum_extension"]="He_theta30+50c_Gamma300_400.logC1.bcc_HLfit12_ANHBC.v1";
    if(trace_quantum==1)identity.values["eos.trace_quantum_extension"]="H_theta12+4s_X3e-5_1e-4.He3_theta30+10s_Y1e-6_1e-5.logC1.phase_Z1e-6.v2";
    if(phase_reuse>0)identity.number("eos.hhe_phase_reuse_radius",phase_reuse);
    if(warm_start==1)identity.values["solver.hhe_phase_warm_start"]="nearest_candidate_0.02.fallback_multiseed.v1";
    if(hhe_trace_margin!=.1)identity.number("eos.hhe_trace_margin",hhe_trace_margin);
    if(thermal_heat_consistent_jacobian)identity.values["structure.thermal_heat_jacobian"]="held_coefficients.v1";
    if(envelope_heat_column)identity.values["structure.envelope_heat"]="degenerate_column.v1";
    if(cold_first_law_limit!=1e-3)identity.number("solver.cold_first_law_limit",cold_first_law_limit);
    if(fingering_coulomb_crystal_exclusion)identity.values["transport.fingering_coulomb_crystal_exclusion"]="gamma175_both_ends.v1";
    if(fingering_metal_trace_ratio!=1e-6)identity.number("transport.fingering_metal_trace_ratio",fingering_metal_trace_ratio);
    if(cold_helium_options && cold_helium_options->alignment_entropy_fade>0)
      identity.number("eos.alignment_entropy_fade_decades",cold_helium_options->alignment_entropy_fade);
    if(bc22_extension==1)identity.values["eos.bc22_proton_extension"]="rs200.theta10.gamma120.exchange0.3.v1";
    if(interface_window==1)identity.values["eos.interface_liquid_window"]="Gamma_mix165_175.tail12_response1e-4.v2";
    if(liquid_extension==1)identity.values["eos.hhe_liquid_extension"]="sampled_solids_Xs0_0p2.margin0p005.X0p80_0p85.v1";
    if(mixed_solid==1)identity.values["eos.hhe_mixed_solid_extension"]="equilibrium_X0p30.sampled_solids105.pc13_charge_entropy.v1";
    if(proton_polarization!="phase_specific") {
      identity.values["eos.hhe_mixed_solid_extension"]="equilibrium_X0p80.sampled_solids147.pc13_charge_entropy.v1";
      identity.values["eos.hhe_proton_polarization"]=proton_polarization=="shared_liquid"?
          "shared_liquid.all_mixtures.OCP_proton_phase_difference.v2":
          "melting_matched.crystal_screening.rs200_4000.cheb16.v1";
    }
    if(trace_solid==1)identity.values["eos.hhe_trace_solid"]="same_composition.Gamma300_350.impurity2e-6_5e-6.v3";
    if(hydrogen_freezing!="off")
      identity.values["eos.hydrogen_freezing"]="conditional."+hydrogen_freezing+
          ".rs200.gamma320.theta45.exchange3.trace_Z1e-16.margin0.1.v1";
    if(interface_latent>0) {std::ostringstream v;v<<std::setprecision(17)<<interface_latent;
      identity.values["eos.interface_latent_scale"]="L0.77kTm_Gamma_mix140_250."+v.str();}
    if(cold_trace==1)identity.values["eos.cold_trace_hydrogen"]="ultratrace_H_theta12+16s_X9e-5_1e-4.v1";
    if(dilute_band==1)identity.values["eos.dilute_hydrogen_band"]="X1e-4_1e-3.theta8+20s_6e-4_1e-3.margin0.1.phaseZ1e-6.v2";
    if(proton_exchange==1)identity.values["eos.proton_exchange_extension"]="rs200.gamma30_160.exchange0.9.theta18.v3";
    if(exchange_scale>0) {std::ostringstream v;v<<std::setprecision(17)<<exchange_scale;
      identity.values["eos.proton_exchange_scale"]="ideal_fermi.virial2.ne_common."+v.str();}
    if(cold_helium_options && cold_helium_options->minimum_solid_gamma!=90)
      identity.number("eos.minimum_solid_gamma",cold_helium_options->minimum_solid_gamma);
    if(groups_on && feedback_on) {
      identity.values["metal_groups.feedback"]="eos_liquid_group_minus_pattern_plus_solid_branch_group_ions.conduction_group_species.v2";
      if(group_in_step) {
        identity.values["metal_groups.energy"]=group_thermal_energy?"thermal_structure_completion.v1":group_mixed_energy?
            "isoenergetic_mixed_regions_in_step.v4":"isoenergetic_fixed_density_in_step.v2";
        identity.number("metal_groups.energy_temperature_guard",group_energy_guard);
      }
      identity.values["metal_groups.definition"]="O16_Ne20_Fe56_GS98residual.CN_ledger_separate.v1";
      identity.number("metal_groups.relative_mobility",group_options.mobility);
      identity.number("metal_groups.solid_relative_mobility",group_options.solid_mobility);
      identity.number("metal_groups.liquid_solid_fraction",group_options.liquid_solid_fraction);
      identity.number("metal_groups.minimum_inert",group_options.minimum_inert);
      identity.values["metal_groups.buoyancy"]="common_face_shares.v1";
    }
    if(cold_helium_options && cold_helium_options->crystal_continuation)
      identity.values["eos.crystal_continuation"]="anchor_theta60_DW-40_Gamma400_rs500_1.2e5_theta1e4.crystal_limit.v1";
    const auto& identities=identity.values;
    const Selections selections{"lifetime.volume_faces.v1","ppcn.sfiii.svh.physical_metals.v1",
      "losses.plasma_neutrino.v1","convection."+mixing_selection+".material_heat_after_D.v1",
      screened_core?"transport.screened_core.material_envelope.v1":"transport.whole_convective_limit.v1"};
    Checkpoint state;
    // Reject incompatible or damaged restarts before allocating/parsing EOS
    // and opacity objects. The configuration's execution controls may change.
    if(!restart.empty()) {
      std::ifstream checkpoint_header(restart);std::string magic;int version{};
      if(!(checkpoint_header>>magic>>version) || magic!="EMBER_EVOLUTION_CHECKPOINT" || (version!=5 && version!=6 && version!=7))
        throw std::invalid_argument("lifetime restart requires a volume-face checkpoint");
      bool saved_heat=version==6;
      if(version==7) {
        int cn{},metal{},heat{};std::string grid;checkpoint_header>>cn>>metal>>grid>>heat;
        saved_heat=heat!=0;
      }
      state=read_checkpoint(restart,points,mass,initial,selections,abundance_tolerance,identities,
                            LuminosityGrid::volume_faces,saved_heat,selected_envelope_mass);
      if(state.model.age>=target)throw std::invalid_argument("target must exceed the saved age");
      if(restart_step_years>0)state.next_dt=std::min(restart_step_years,maximum_dt/year)*year;
    }
    const auto make_material=[&](std::optional<ColdHeliumOptions> options) {
      return std::make_unique<VariableMetalHelmholtzEos>(eos_path,HelmholtzTableEos::Mixture::allow_documented_proxy,
        low_metal_interpolation=="quadratic_local"?VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic_local:
        low_metal_interpolation=="quadratic"?VariableMetalHelmholtzEos::LowMetalInterpolation::quadratic
                                            :VariableMetalHelmholtzEos::LowMetalInterpolation::cubic,
        cold_eos_path,ion_quantum=="liquid_bc22",options,
        helium_isotopes=="number_density"?VariableMetalHelmholtzEos::IsotopeInterpolation::number_density
                                         :VariableMetalHelmholtzEos::IsotopeInterpolation::tabulated,
        composition_slopes=="local_helium_side"?VariableMetalHelmholtzEos::CompositionSlopes::local_helium_side
                                               :VariableMetalHelmholtzEos::CompositionSlopes::spline,
        ionic_model=="pc13"?IonicModel::pc13:IonicModel::source);
    };
    auto original_material=make_material(cold_helium_options);
    std::unique_ptr<VariableMetalHelmholtzEos> liquid_material;
    std::unique_ptr<HHeEquilibriumEos> phase_material;
    if(hhe_phase=="equilibrium") {
      auto options=*cold_helium_options;
      options.mixture_phase=false;options.deep_solid=false;options.max_helium_gamma=options.phase_liquid_gamma;
      options.phase_model_branch=true;
      liquid_material=make_material(options);
      phase_material=std::make_unique<HHeEquilibriumEos>(*original_material,*liquid_material,*cold_helium_options);
    }
    const MaterialEos& table_eos=phase_material?static_cast<const MaterialEos&>(*phase_material):*original_material;
    const auto selected_solid=[&](double T,double rho,const Composition& c) {
      return phase_material?phase_material->solid_response(T,rho,c):
        cold_helium_solid_response(T,rho,c,*cold_helium_options);
    };
    DeuteriumApproxEos eos(table_eos);
    const RadiativeOpacity::Tables opacity_tables{low_path,warm_path,bridge_path,hot_path,
        cold_opacity_path,cold_opacity_scale,low_dense_max_logR,low_dense_scale};
    auto source_radiation=opacity_extension?std::make_shared<RadiativeOpacity>(opacity_tables,*opacity_extension)
        :std::make_shared<RadiativeOpacity>(opacity_tables);
    auto table_conduction=std::make_shared<TabulatedConduction>(conduction_path);
    std::shared_ptr<Conduction> conduction=table_conduction;
    if(conduction_envelope=="temperature_join")
      conduction=std::make_shared<HotConduction>(*table_conduction);
    else if(conduction_envelope=="molecular_hydrogen")
      conduction=std::make_shared<MolecularHydrogenConduction>(*table_conduction,molecular_conduction_scale);
    std::shared_ptr<CoolSpitzerConduction> cool_conduction;
    if(conduction_low_T_spitzer==1) {
      if(conduction_envelope!="ionized")throw std::invalid_argument("cool Spitzer approximation requires ionized conduction source");
      cool_conduction=std::make_shared<CoolSpitzerConduction>(conduction);
      conduction=cool_conduction;
    }
    std::shared_ptr<ConductiveInteriorOpacity> continued_radiation;
    std::shared_ptr<Opacity> radiation=source_radiation;
    if(conductive_opacity==1) {
      auto domain=ConductiveInteriorOpacity::Domain{};
      // The cool ATOMIC source starts at log10(T/K)=5.7. Both density
      // anchors must still exist, and the radiative heat bound is unchanged.
      if(ionized_interior)domain.minimum_T=std::pow(10.,5.7);
      continued_radiation=std::make_shared<ConductiveInteriorOpacity>(*source_radiation,*conduction,conductive_opacity_uncertainty,conductive_opacity_scale,domain);
      radiation=continued_radiation;
    }
    std::shared_ptr<ConductiveInteriorOpacity> envelope_radiation;
    if(envelope_opacity==1) {
      // Complete the density join before the hot hydrogen source reaches
      // log R = 3.5 at its lowest selected temperature, log T = 5.6.
      // That corner lies at rho = 199.5 g/cm^3.
      // Recover the supported radiative source across the conduction turn-on.
      const auto domain=ionized_interior
          ?ConductiveInteriorOpacity::ionized_hydrogen_envelope_domain()
          :ConductiveInteriorOpacity::hydrogen_envelope_domain();
      envelope_radiation=std::make_shared<ConductiveInteriorOpacity>(*radiation,*conduction,envelope_opacity_uncertainty,envelope_opacity_scale,domain);
      radiation=envelope_radiation;
    }
    // Outermost: in admitted pressure-ionized H/He with x >= 50 the inner chain is not called.
    // Fingering receives the same radiative opacity.
    std::shared_ptr<PlasmaCutoffOpacity> cutoff_radiation;
    if(plasma_cutoff==1) {
      cutoff_radiation=std::make_shared<PlasmaCutoffOpacity>(*radiation,plasma_cutoff_base);
      radiation=cutoff_radiation;
    }
    CombinedOpacity combined(radiation,conduction);
    const auto selected_envelope_metals=envelope_metals=="neutral"?EnvelopeMetals::neutral
        :(envelope_metals=="ionized"?EnvelopeMetals::ionized:EnvelopeMetals::reject);
    std::unique_ptr<EnvelopeSource> envelope_source;
    std::unique_ptr<EnvelopeSourceDensity> envelope_density;
    if(!envelope_source_path.empty()) {
      envelope_source=std::make_unique<EnvelopeSource>(envelope_source_path.string());
      envelope_density=std::make_unique<EnvelopeSourceDensity>(*envelope_source,selected_envelope_metals);
    }
    std::unique_ptr<GibbsEnvelope> gibbs_envelope;
    if(envelope_eos=="gibbs_hhe")gibbs_envelope=std::make_unique<GibbsEnvelope>(gibbs_files,selected_envelope_metals);
    const EnvelopeThermodynamics* envelope_thermodynamics=gibbs_envelope
        ?static_cast<const EnvelopeThermodynamics*>(gibbs_envelope.get()):envelope_density.get();
    const PressureDensity& atmosphere_density=envelope_thermodynamics
        ?static_cast<const PressureDensity&>(*envelope_thermodynamics):eos;
    CompositionAtmosphereGrid table_atmosphere(atmosphere_density,atmosphere_path,CompositionAtmosphereGrid::Mixture::allow_documented_proxy);
    std::unique_ptr<FixedMetalAtmosphere> fixed_metal_atmosphere;
    if(atmosphere_metals=="bounded_fixed_Z")fixed_metal_atmosphere=std::make_unique<FixedMetalAtmosphere>(
        atmosphere_density,table_atmosphere,atmosphere_delta_Z);
    const Atmosphere& contraction_atmosphere=fixed_metal_atmosphere
        ?static_cast<const Atmosphere&>(*fixed_metal_atmosphere):table_atmosphere;
    std::unique_ptr<CompositionAtmosphereGrid> main_atmosphere;
    std::unique_ptr<FixedMetalAtmosphere> fixed_main_atmosphere;
    std::unique_ptr<AtmosphereOverlap> atmosphere_overlap;
    if(!main_atmosphere_path.empty()) {
      main_atmosphere=std::make_unique<CompositionAtmosphereGrid>(atmosphere_density,main_atmosphere_path,
          CompositionAtmosphereGrid::Mixture::allow_documented_proxy);
      if(atmosphere_metals=="bounded_fixed_Z")fixed_main_atmosphere=std::make_unique<FixedMetalAtmosphere>(
          atmosphere_density,*main_atmosphere,atmosphere_delta_Z);
      const Atmosphere& main=fixed_main_atmosphere?static_cast<const Atmosphere&>(*fixed_main_atmosphere):*main_atmosphere;
      atmosphere_overlap=std::make_unique<AtmosphereOverlap>(atmosphere_density,contraction_atmosphere,main,atmosphere_join);
    }
    std::unique_ptr<PressureMatchedAtmosphere> pressure_matched,pressure_warm;
    std::unique_ptr<PressureAtmosphereOverlap> pressure_overlap;
    if(!pressure_matched_path.empty()) {
      if(!envelope_thermodynamics && envelope_eos!="interior")
        throw std::invalid_argument("atmosphere_pressure_matched requires the native envelope");
      if(!metal_atmosphere_path.empty() || !hydrogen_atmosphere_path.empty() || !hydrogen_envelope_path.empty())
        throw std::invalid_argument("pressure-matched atmospheres cannot use optical-depth composition blends");
      pressure_matched=std::make_unique<PressureMatchedAtmosphere>(atmosphere_density,pressure_matched_path.string());
      if(!pressure_warm_path.empty()) {
        pressure_warm=std::make_unique<PressureMatchedAtmosphere>(atmosphere_density,pressure_warm_path.string());
        if(std::abs(pressure_warm->pressure()/pressure_matched->pressure()-1)>1e-12)
          throw std::invalid_argument("pressure atmosphere overlap requires the same gas pressure");
        pressure_overlap=std::make_unique<PressureAtmosphereOverlap>(atmosphere_density,*pressure_matched,
            *pressure_warm,pressure_join_low,pressure_join_high);
      }
    }
    const Atmosphere& reference_boundary=pressure_overlap?static_cast<const Atmosphere&>(*pressure_overlap)
        :pressure_matched?static_cast<const Atmosphere&>(*pressure_matched)
        :atmosphere_overlap?static_cast<const Atmosphere&>(*atmosphere_overlap):contraction_atmosphere;
    std::unique_ptr<MetalAtmosphereChain> metal_atmosphere;
    std::unique_ptr<MetalIntervalAtmosphere> metal_overlap;
    if(!metal_atmosphere_path.empty()) {
      const double z=main_atmosphere->reference_metallicity();
      if(metal_join_high>z || metal_join_low<z-atmosphere_delta_Z)
        throw std::invalid_argument("metal atmosphere overlap exceeds the fixed-Z reference allowance");
      metal_atmosphere=std::make_unique<MetalAtmosphereChain>(atmosphere_density,*main_atmosphere,metal_atmosphere_path,z);
      metal_overlap=std::make_unique<MetalIntervalAtmosphere>(atmosphere_density,*metal_atmosphere,
          reference_boundary,metal_join_low,metal_join_high);
    }
    const Atmosphere& metal_boundary=metal_overlap
        ?static_cast<const Atmosphere&>(*metal_overlap):reference_boundary;
    std::unique_ptr<HydrogenIntervalAtmosphere> hydrogen_atmosphere;
    if(!hydrogen_atmosphere_path.empty())hydrogen_atmosphere=std::make_unique<HydrogenIntervalAtmosphere>(
        atmosphere_density,metal_boundary,hydrogen_atmosphere_path);
    const Atmosphere& hydrogen_boundary=hydrogen_atmosphere
        ?static_cast<const Atmosphere&>(*hydrogen_atmosphere):metal_boundary;
    std::unique_ptr<HydrogenEnvelopeAtmosphere> hydrogen_envelope;
    if(!hydrogen_envelope_path.empty())hydrogen_envelope=std::make_unique<HydrogenEnvelopeAtmosphere>(
        atmosphere_density,hydrogen_boundary,hydrogen_envelope_path);
    // v2: every table boundary is reached through the shared edge rule.
    V2EdgeAtmosphere v2_edge_atmosphere(atmosphere_density,hydrogen_envelope
        ?static_cast<const Atmosphere&>(*hydrogen_envelope):hydrogen_boundary);
    std::unique_ptr<V2HotBlock> v2_hot_block;
    if(!v2_hot_block_path.empty()) {
      v2_hot_block=std::make_unique<V2HotBlock>(v2_hot_block_path);
      v2_edge_atmosphere.set_hot_block(v2_hot_block.get());
    }
    TraceDeuteriumAtmosphere thin_atmosphere(atmosphere_density,v2_edge_atmosphere);
    // v2 look-ahead (solar-grid-v2-dec07): EMBER_V2_SURFACE_PROBE names a file of
    // "label Teff log10(g) XH XHe3 Z" rows. Each is evaluated through the complete table boundary of
    // this configuration and reported; nothing is evolved.
    if(const char* probe_path=std::getenv("EMBER_V2_SURFACE_PROBE")) {
      std::cout.precision(12);
      std::ifstream probe(probe_path);std::string label;double teff{},logg{},xh{},x3{},z{};
      double z0=0;for(std::size_t k=3;k<8;++k)z0+=initial.X[k];
      while(probe>>label>>teff>>logg>>xh>>x3>>z) {
        Composition c=initial;c.X[8]=0;for(std::size_t k=3;k<8;++k)c.X[k]=initial.X[k]*z/z0;
        c.X[0]=xh;c.X[1]=x3;c.X[2]=1-xh-x3-z;
        try {
          const auto s=thin_atmosphere.eval(teff,std::pow(10.,logg),c);
          std::cout<<"PROBE ok "<<label<<' '<<teff<<' '<<logg<<' '<<xh<<' '<<x3<<' '<<z<<' '<<s.T<<' '<<s.P<<' '<<s.dlnT_dlnTeff<<' '<<s.dlnP_dlnTeff<<' '<<s.dlnT_dlng<<' '<<s.dlnP_dlng<<'\n';
        }catch(const std::exception& e) {
          std::cout<<"PROBE FAIL "<<label<<' '<<teff<<' '<<logg<<' '<<xh<<' '<<x3<<' '<<z<<" : "<<e.what()<<'\n';
        }
      }
      std::cout.flush();std::exit(0);
    }
    std::unique_ptr<EnvelopeAtmosphere> native_envelope;
    if(envelope_thermodynamics) {
      native_envelope=std::make_unique<EnvelopeAtmosphere>(thin_atmosphere,combined,*envelope_thermodynamics,
          1.9,mass,selected_envelope_mass,20);
    }
    if(envelope_eos=="interior")native_envelope=std::make_unique<EnvelopeAtmosphere>(
        thin_atmosphere,combined,eos,1.9,mass,selected_envelope_mass,20);
    if(native_envelope) {
      native_envelope->integration_tolerance(envelope_integration_tolerance);
      native_envelope->integration_method(envelope_integration_method=="automatic"
          ?EnvelopeIntegration::automatic:envelope_integration_method=="rk4"
          ?EnvelopeIntegration::rk4:envelope_integration_method=="sdirk2"
            ?EnvelopeIntegration::sdirk2:EnvelopeIntegration::backward_euler);
      native_envelope->evaluation_threads(static_cast<std::size_t>(threads));
      native_envelope->jacobian_reuse(envelope_jacobian_radius);
      native_envelope->exact_value_reuse(envelope_exact_reuse==1);
    }
    const Atmosphere& atmosphere=native_envelope?static_cast<const Atmosphere&>(*native_envelope)
        :(deep_envelope?static_cast<const Atmosphere&>(*deep_envelope):thin_atmosphere);
    PPCNNetwork nuclear(PPRates::solar_fusion_iii,PPScreening::salpeter_van_horn,PPRates::solar_fusion_iii);
    PlasmaNeutrinoLosses losses;ScreenedCollisionTransport collisions(collision_path.string(),
        electron_pair_model=="degenerate_limit"?ScreenedCollisionTransport::ElectronPairs::degenerate_limit
                                             :ScreenedCollisionTransport::ElectronPairs::tabulated);
    ScreenedMetalMicroscopicTransport microscopic(table_eos,collisions,true,minimum_temperature,{true,true,true},true);
    microscopic.use_cold_domain(cold_floor_T,cold_floor_rho);
    microscopic.use_cold_trace_metal_cutoff(trace_metal_cutoff);
    microscopic.use_envelope_trace_metal_cutoff(envelope_trace_cutoff);
    microscopic.use_exponential_metal_flux(metal_flux=="exponential");
    microscopic.use_species_mobility_scale(species_mobility_scale);
    if(solid_mobility>=0)microscopic.use_phase_mobility(selected_solid,solid_mobility);
    set_composition_buoyancy_reuse(buoyancy_spacing,verify_responses==1);
    set_screening_reuse(screening_spacing);
    set_quantum_screening(quantum_screening);
    set_quantum_burning_fuel_limit(quantum_fuel_limit);
    set_dense_nuclear_model(dense_model);
    set_dense_nuclear_rate_scale(dense_rate_scale);
    set_dense_nuclear_pairing(dense_pairing);
    if(eos_radius>0)microscopic.use_eos_taylor(eos_radius,verify_responses==1);
    std::shared_ptr<CollisionTaylorCache> collision_reuse;
    if(collision_radius>0) {
      collision_reuse=std::make_shared<CollisionTaylorCache>(collision_radius,points,collision_verify==1);
      microscopic.use_collision_taylor(collision_reuse);
    }
    ConvectiveMaterialHeat convective_heat(table_eos,*conduction);
    EnvelopeTransport envelope_heat(convective_heat,microscopic,heat_lower,
        screened_core?heat_upper:1.5*minimum_temperature);
    envelope_heat.use_unresolved_hydrogen_limit(trace_hydrogen==1);
    Physics early{&eos,&combined,&nuclear,1.9,ConvectiveCriterion::ledoux};early.neutrino_losses=&losses;early.explicit_metal_mixing_only=true;
    if(radioactive){early.radioactive_source=&*radioactive;early.radioactive_inventory_scale=radioactive_inventory_scale(initial);}
    auto later=early;later.opacity=radiation.get();later.microscopic=&convective_heat;later.explicit_metal_mixing_only=false;
    if(screened_core)later.microscopic=&envelope_heat;
    std::unique_ptr<BrownFingeringTransport> finger;
    if(fingering=="brown_two_composition") {
      finger=std::make_unique<BrownFingeringTransport>(table_eos,*radiation,envelope_heat,collisions,oscillatory);
      finger->select_viscosity({viscosity_hold==1,viscosity_scale});
      finger->select_trace_abundance_limit(fingering_trace_limit);
      finger->select_warm_thermohaline(warm_thermohaline);
      finger->select_pattern_metal_mixture(fingering_pattern=="on");
      if(fingering_jacobian=="frozen_coefficients")
        finger->select_jacobian(BrownFingeringTransport::Jacobian::frozen_coefficients);
      if(finger && fingering_lagged==1)finger->select_lagged(true);
      if(fingering_jacobian_reuse>0)finger->select_jacobian_reuse(fingering_jacobian_reuse,static_cast<std::size_t>(count)+1);
      if(cold_helium_options && cold_helium_options->mixture_phase)
        finger->exclude_solid([&](double T,double rho,const Composition& c) {
          return selected_solid(T,rho,c)[0];
        });
      later.microscopic=finger.get();
    }
    EvolutionOptions options;options.relaxation.zone_threads=static_cast<std::size_t>(threads);options.abundance_tolerance=abundance_tolerance;
    options.species_integrated_balance_tolerance=species_balance;
    if(coupling_iterations>0)options.max_coupling_iterations=static_cast<std::size_t>(coupling_iterations);
    if(inner_residual>0)options.relaxation.residual_tolerance=inner_residual;
    if(inner_correction>0)options.relaxation.correction_tolerance=inner_correction;
    options.relaxation.luminosity_balance_tolerance=structure_balance;
    options.relaxation.surface_luminosity_correction=correction_scale=="surface";
    options.relaxation.surface_luminosity_scale=luminosity_scale=="surface";
    options.relaxation.phase_energy_coordinate=phase_energy_coordinate==1;
    options.relaxation.phase_kink_chop=phase_kink_chop>=1;
    options.relaxation.phase_kink_isobar=phase_kink_chop==2;
    options.relaxation.luminosity_correction_tolerance=luminosity_correction;
    options.linearized_burning=linearized_burning==1;
    options.coupling_acceleration=accelerate_coupling==1;
    options.inexact_species_iterations=inexact_species==1;
    options.metal_species_local_tolerance=local_species;
    options.metal_species_tolerance_scale_years=species_tolerance_scale;
    options.metal_species_stall_tolerance=species_stall;
    options.species_adaptive_damping=adaptive_damping==1;
    options.inventory_energy_tolerance=inventory_energy;
    options.max_abundance_change=abundance_cap;
    options.abundance_cap_after_mixing=cap_after_mixing==1;
    options.homogeneous_abundance_tolerance=std::min(1e-15,abundance_tolerance);
    options.coupling_stop_tolerance=coupling_stop;
    options.verify_coupling_candidate=verify_coupling==1;
    if(material_heat>0)options.material_heat_tolerance=material_heat;
    options.verification_residual_tolerance=verification_residual;
    options.verification_correction_tolerance=verification_correction;
    if(restart.empty()) {
      ContractingSource seed_source(nuclear,entropy_loss);auto seed_physics=early;seed_physics.nuclear=&seed_source;
      double seed_radius=radius,seed_teff=teff;
      if(native_envelope) {
        const auto surface=native_envelope->from_photosphere(teff,radius,initial);
        seed_radius=surface.r_base;seed_teff=teff*std::sqrt(radius/seed_radius);
      }
      const auto guess=contracting_guess(points,mass,seed_radius,seed_teff,initial,seed_physics,atmosphere,selected_envelope_mass);
      auto solved=relax(guess,seed_physics,atmosphere,options.relaxation);
      if(!solved.converged)throw std::runtime_error("Hayashi initial model: "+solved.message);
      for(const auto& c:solved.model.comp)if(c!=initial)throw std::runtime_error("initial relaxation changed isotope inventory");
      state={std::move(solved.model),dt,0,0};
    }
    if(state.model.age>=target)throw std::invalid_argument("target must exceed the saved age");
    fs::create_directories(work);write_checkpoint(work/"seed.checkpoint",state,selections,abundance_tolerance,identities);
    std::ofstream execution(work/"execution.json");execution<<std::setprecision(17)
      <<"{\"configuration_path\":"<<std::quoted(config.string())<<",\"configuration_fnv1a\":"<<std::quoted(file_identity(config))
      <<",\"restart_path\":"<<std::quoted(restart)<<",\"zone_threads\":"<<threads
      <<",\"restart_step_years\":"<<restart_step_years
      <<",\"effective_initial_step_years\":"<<state.next_dt/year
      <<",\"initial_step_years\":"<<dt/year<<",\"maximum_step_years\":"<<maximum_dt/year
      <<",\"maximum_steps\":"<<maximum_steps<<",\"maximum_cpu_seconds\":"<<maximum_cpu<<"}\n";
    std::ofstream history(work/"history.jsonl"),attempts(work/"attempts.jsonl");history<<std::setprecision(17);attempts<<std::setprecision(17);
    const auto record=[&](double step,double error,const HomogeneousCheck& guard) {
      const auto& m=state.model;const auto w=nodal_mass_weights(m);double H=0,Y3=0,D=0,Lnuc=0,LD=0;
      std::vector<double> eps(m.size());std::size_t burning_peak=0,he3_peak=0;
      std::size_t omitted_cells=0;double omitted_mass=0,omitted_fuel_energy=0;
      for(std::size_t i=0;i<m.size();++i) {
        H+=w[i]*m.comp[i][Species::H1];Y3+=w[i]*m.comp[i][Species::He3];D+=w[i]*m.comp[i][Species::H2];
        eps[i]=nuclear.eval(m.T(i),m.rho(i),m.comp[i]).eps;Lnuc+=w[i]*eps[i];
        if(m.comp[i][Species::H2]>0) {
          auto other=m.comp[i];const double xd=other[Species::H2];other[Species::H2]=0;
          LD+=w[i]*deuterium_capture(m.T(i),m.rho(i),other,xd).source.eps;
        }
        if(eps[i]>eps[burning_peak])burning_peak=i;
        if(m.comp[i][Species::He3]>m.comp[he3_peak][Species::He3])he3_peak=i;
        if(quantum_fuel_limit>0 && m.T(i)>=1e5) {
          bool omitted=false;
          for(auto r:{PPReaction::pp,PPReaction::he3_he3,PPReaction::he3_he4,PPReaction::deuterium_p})
            omitted|=pp_screening(m.T(i),m.rho(i),m.comp[i],r,PPScreening::salpeter_van_horn).reaction_omitted;
          for(auto r:{CNReaction::c12_p,CNReaction::c13_p,CNReaction::n14_p})
            omitted|=cn_screening(m.T(i),m.rho(i),m.comp[i],r,PPScreening::salpeter_van_horn).reaction_omitted;
          if(omitted) {
            ++omitted_cells;omitted_mass+=w[i];
            // Rounded rest-energy ceilings to He4, including daughter protons.
            // Current inventory only: this does not bound future fuel inflow.
            omitted_fuel_energy+=w[i]*(6.5e18*m.comp[i][Species::H1]
              +5.8e18*m.comp[i][Species::H2]+4.5e18*m.comp[i][Species::He3]);
          }
        }
      }
      // Contiguous cells above half the peak specific nuclear power. This
      // describes the resolved burning region; it is not a convergence test.
      std::size_t left=burning_peak,right=burning_peak;
      double inner_q=0,outer_q=0;std::size_t burning_cells=0;
      if(eps[burning_peak]>0) {
        const double half=.5*eps[burning_peak];
        while(left>0 && eps[left-1]>=half)--left;
        while(right+1<m.size() && eps[right+1]>=half)++right;
        inner_q=left==0?0:.5*(m.m[left-1]+m.m[left])/m.M;
        outer_q=right+1==m.size()?1:.5*(m.m[right]+m.m[right+1])/m.M;
        burning_cells=right-left+1;
      }
      double R=m.r(m.size()-1);const double L=m.y.back().L;
      double Teff=std::pow(L/(4*M_PI*constants::sigma_SB*R*R),.25);
      if(deep_envelope) {
        const auto surface=deep_envelope->photosphere_R_Teff(Teff,constants::G*m.M/(R*R),m.comp.back());
        R=surface[0];Teff=surface[1];
      } else if(native_envelope) {
        const auto surface=native_envelope->photosphere(Teff,constants::G*m.M/(R*R),m.comp.back());
        R=surface.R;Teff=surface.Teff;
      }
      const auto purity=pure_h_reservoir(m,inventory_tolerance);
      history<<"{\"years\":"<<m.age/year<<",\"step_years\":"<<step/year<<",\"accepted\":"<<state.accepted<<",\"rejected\":"<<state.rejected
        <<",\"pure_h_reservoir_trace_bound_g\":"<<purity.trace_mass_g
        <<",\"pure_h_layer_inner_q\":"<<purity.inner_q
        <<",\"pure_h_reservoir_eligible\":"<<purity.eligible
        <<",\"radius_Rsun\":"<<R/constants::Rsun<<",\"Teff_K\":"<<Teff
        <<",\"luminosity_Lsun\":"<<L/constants::Lsun<<",\"nuclear_fraction\":"<<Lnuc/L<<",\"central_T_K\":"<<m.T(0);
      if(radioactive) {
        const auto r=radioactive->rates(m.age);double Lrad=0,Lnu=0;
        for(std::size_t i=0;i<m.size();++i) {
          const double carrier=radioactive_inventory_scale(initial)*radioactive_carrier(m.comp[i]);
          Lrad+=w[i]*(r.deposited_per_metal*carrier+r.deposited_per_mass);
          Lnu+=w[i]*(r.neutrino_per_metal*carrier+r.neutrino_per_mass);
        }
        history<<",\"radioactive_luminosity_erg_s\":"<<Lrad<<",\"radioactive_neutrino_luminosity_erg_s\":"<<Lnu
          <<",\"radioactive_fraction\":"<<Lrad/L;
      }
      history
        <<",\"central_density_g_cm3\":"<<m.rho(0)<<",\"central_X\":"<<m.comp.front()[Species::H1]
        <<",\"central_He3\":"<<m.comp.front()[Species::He3]
        <<",\"eps_nuc_peak_erg_g_s\":"<<eps[burning_peak]
        <<",\"eps_nuc_peak_q\":"<<(eps[burning_peak]>0?m.m[burning_peak]/m.M:0)
        <<",\"burning_half_max_inner_q\":"<<inner_q<<",\"burning_half_max_outer_q\":"<<outer_q
        <<",\"burning_half_max_cells\":"<<burning_cells
        <<",\"He3_peak\":"<<m.comp[he3_peak][Species::He3]
        <<",\"He3_peak_q\":"<<(m.comp[he3_peak][Species::He3]>0?m.m[he3_peak]/m.M:0)
        <<",\"H_mass_g\":"<<H<<",\"He3_mass_g\":"<<Y3<<",\"D_mass_g\":"<<D<<",\"surface_X\":"<<m.comp.back().X[0]
        <<",\"deuterium_luminosity_erg_s\":"<<LD
        <<",\"quantum_burning_omitted_cells\":"<<omitted_cells
        <<",\"quantum_burning_omitted_mass_g\":"<<omitted_mass
        <<",\"quantum_burning_current_fuel_energy_erg\":"<<omitted_fuel_energy
        <<",\"surface_Z\":"<<m.comp.back().Z()<<",\"error_norm\":"<<error<<",\"initial_D_approximation\":"<<has_D(m)
        <<",\"omitted_mixing_heat_fraction\":"<<(has_D(m)?guard.maximum_heat_fraction:0)<<",\"gross_mixing_heat_fraction\":"<<guard.maximum_gross_heat_fraction
        <<",\"initial_deuterium_heat_limit\":"<<initial_D_heat_limit
        <<",\"initial_deuterium_gradient_estimate\":"<<guard.D_gradient_estimate
        <<",\"burn_gradient_estimate\":"<<guard.burn_gradient_estimate<<",\"drift_gradient_proxy\":"<<guard.drift_gradient_proxy
        <<",\"kinetic_heat_proxy\":"<<guard.kinetic_heat_proxy
        <<",\"convective_mass_fraction\":"<<guard.convective_mass_fraction
        <<",\"radiative_boundaries\":"<<guard.radiative_boundaries
        <<",\"relative_mixing_gradient\":"<<guard.maximum_relative_mixing_gradient
        <<",\"convective_travel_years\":"<<guard.travel_years;
      if(lithium_on)history<<",\"Li7_log_ratio\":"<<lithium.log_ratio<<",\"Li7_rate_per_year\":"<<lithium.rate*year
        <<",\"Li7_destructions_per_initial_atom_s\":"<<(lithium.valid?lithium.rate*std::exp(lithium.log_ratio):0)
        <<",\"Li7_complete_history\":"<<lithium.complete<<",\"Li7_origin_age_years\":"<<lithium.origin_age/year
        <<",\"Li7_valid_fully_convective\":"<<lithium.valid;
      history<<",\"cpu_seconds\":"<<double(std::clock()-cpu_start)/CLOCKS_PER_SEC<<"}\n";history.flush();
    };
    EvolutionControlOptions control;
    control.step=options;control.step.convective_mixing=ConvectiveMixing::instantaneous;
    control.abundance_step_target=abundance_step_target;
    control.convergence_failure_fraction=failure_fraction;
    control.convergence_failure_memory_growth=failure_growth;
    control.convergence_failure_quiet_steps=static_cast<std::size_t>(quiet_steps);
    control.convergence_failure_quiet_error=quiet_error;control.convergence_failure_quiet_growth=quiet_growth;
    control.target_sliver_fraction=target_sliver;
    control.target_age=target;control.maximum_dt=maximum_dt;
    control.structure_tolerance=structure_tolerance;control.species_tolerance=species_tolerance;
    control.energy_tolerance=energy_tolerance;control.maximum_steps=maximum_steps;
    control.predict_structure=structure_prediction=="linear";
    control.richardson_extrapolation=richardson==1;
    control.relaxed_intervals=static_cast<std::size_t>(relaxed_intervals);
    control.relaxed_accuracy_factor=relaxed_factor;
    control.maximum_cpu_seconds=maximum_cpu;
    // A failed trial must not replace the accepted model. Retry with a shorter
    // interval under the same audits; the controller bounds repeated rejection.
    control.audit_failure_is_fatal=false;
    HomogeneousCheck guard;
    double envelope_maximum_thermal_fraction=0,envelope_maximum_nuclear_fraction=0,envelope_maximum_base_T=0;
    std::size_t pure_h_radiative_assessments=0;
    double pure_h_maximum_trace_bound=0;
    EvolutionControlHooks hooks;
    hooks.physics=[&](const Model& m)->const Physics& {return has_D(m)?early:later;};
    hooks.configure_step=[&](const Model& m,EvolutionOptions& selected) {
      const bool initial_D=has_D(m);
      selected.convective_mixing=initial_D?ConvectiveMixing::instantaneous:mixing_mode;
      selected.instantaneous_mixing_below_T=initial_D?0:instantaneous_below;
      selected.finite_partition_instantaneous_only=!initial_D && finite_partition=="instantaneous";
      selected.central_mixing_temperature_drop=initial_D?0:central_T_drop;
      selected.central_mixing_maximum_mass_fraction=central_q;
      selected.boundary_reversal_hold=initial_D?0:static_cast<std::size_t>(reversal_hold);
      selected.boundary_hold_margin=hold_margin;
      selected.boundary_hold_maximum_faces=static_cast<std::size_t>(hold_faces);
      selected.boundary_hold_mixed=hold_mixed==1;
      // The initial homogeneous solve has no microscopic metal transport.
      // Apply its local solver tolerance only after that transport is active.
      selected.metal_species_local_tolerance=initial_D?0:local_species;
    };
    hooks.species_difference=[group_in_step](const Composition& x,const Composition& y) {
      const auto a=metal_cn_abundances(x),b=metal_cn_abundances(y);double difference=0;
      for(std::size_t k=0;k<METAL_CN_SIZE;++k)difference=std::max(difference,std::abs(a[k]-b[k]));
      // In-step group coupling: also compare group mass abundances (inert metal mass times share).
      if(group_in_step && x.inert_group_shares && y.inert_group_shares)
        for(std::size_t k=0;k<4;++k)difference=std::max(difference,std::abs(a[5]*(*x.inert_group_shares)[k]-b[5]*(*y.inert_group_shares)[k]));
      return difference;
    };
    hooks.audit=[&](const Model& old,const EvolutionStep& step,double duration) {
      auto audit=check_interval(old,step,duration,nuclear,inventory_tolerance,std::max(2e-7,2*structure_balance),inventory_energy);
      if(std::getenv("EMBER_RELAX_DIAGNOSTIC"))
        std::cerr<<std::setprecision(9)<<"trial audit: start="<<old.age/year
          <<" yr, dt="<<duration/year<<" yr, converged="<<step.converged
          <<", first_law="<<audit.first_law<<", CPU="<<double(std::clock()-cpu_start)/CLOCKS_PER_SEC
          <<", message="<<step.message<<'\n';
      if(step.converged && native_envelope && selected_envelope_mass>0) {
        const auto& m=step.model;const auto i=m.size()-1;
        const auto a=eos.eval(old.T(i),old.rho(i),old.comp[i]);
        const auto b=eos.eval(m.T(i),m.rho(i),m.comp[i]);
        const double light=std::min(old.y.back().L,m.y.back().L);
        // Conservative base-reservoir scale: absolute internal-energy change
        // plus pressure work, without cancellation. It is an approximation
        // check, separate from the full-star conservation audit.
        const double power=selected_envelope_mass*(std::abs(b.E-a.E)
          +std::max(a.P,b.P)*std::abs(1/m.rho(i)-1/old.rho(i)))/duration;
        // Optional first-law measure: dE+P dV with its real cancellation, at the same base state.
        const double signed_power=selected_envelope_mass*std::abs(b.E-a.E+.5*(a.P+b.P)*(1/m.rho(i)-1/old.rho(i)))/duration;
        const double fraction=(envelope_thermal_signed?signed_power:power)/light;
        if(envelope_thermal_signed)std::fprintf(stderr,"envelope thermal fraction: first-law %.3e unsigned %.3e\n",signed_power/light,power/light);
        if(!std::isfinite(fraction) || light<=0 || fraction>envelope_thermal_limit) {
          std::ostringstream message;
          message<<std::setprecision(4)<<"native envelope thermal reservoir fraction "<<fraction
            <<" exceeds assessed limit "<<envelope_thermal_limit;
          throw std::domain_error(message.str());
        }
        envelope_maximum_thermal_fraction=std::max(envelope_maximum_thermal_fraction,fraction);
      }
      return audit;
    };
    hooks.assess=[&](const Model& m,std::span<const std::array<double,3>> rates) {
      if(selected_envelope_mass>0) {
        const double minimum_envelope_T=native_envelope?envelope_base_floor:(cold_eos_path.empty()?2e5:3e5);
        const double maximum_envelope_T=native_envelope?5e7:1e6; // v2: was 2e6; the Gibbs potentials continue above their top row (envelope_gibbs.cpp)
        if(m.T(m.size()-1)<minimum_envelope_T || m.T(m.size()-1)>maximum_envelope_T)
          throw std::domain_error("envelope base outside assessed thermal regime");
        envelope_maximum_base_T=std::max(envelope_maximum_base_T,m.T(m.size()-1));
        if(native_envelope && m.T(m.size()-1)>1e6) {
          const double fraction=selected_envelope_mass*std::abs(nuclear.eval(m.T(m.size()-1),m.rho(m.size()-1),m.comp.back()).eps)/m.y.back().L;
          if(!std::isfinite(fraction) || fraction>.0001)
            throw std::domain_error("native envelope nuclear reservoir exceeds assessed heating fraction");
          envelope_maximum_nuclear_fraction=std::max(envelope_maximum_nuclear_fraction,fraction);
        }
        const auto regions=convective_mixing_regions(m,has_D(m)?early:later,options.relaxation.zone_threads);
        if(regions.back().second-regions.back().first<2) {
          const auto purity=pure_h_reservoir(m,inventory_tolerance);
          if(!native_envelope || !purity.eligible) {
            // v2 (solar-grid-v2-dec07): a radiative, mixed-composition base (0.15 Msun at 5475 K) is
            // reported once and accepted: the envelope takes the composition of the outermost cell.
            static bool told=false;
            if(!told){told=true;std::fprintf(stderr,"v2: envelope reservoir has a radiative base that is not a pure-H layer; continuing\n");}
          } else {
          ++pure_h_radiative_assessments;
          pure_h_maximum_trace_bound=std::max(pure_h_maximum_trace_bound,purity.trace_mass_g);
          }
        }
      }
      const bool initial_D=has_D(m);convective_heat.diagnostic_rates=rates;envelope_heat.diagnostic_rates=rates;
      try {
        auto selected=options;hooks.configure_step(m,selected);
        guard=screened_core && !initial_D && !rates.empty()
          ?check_envelope_transport(m,later,envelope_heat,rates,minimum_temperature,mixing_gradient,selected)
          :check_initial_convection(m,initial_D?early:later,table_eos,nuclear,initial_D,initial_D_heat_limit);
        convective_heat.diagnostic_rates={};envelope_heat.diagnostic_rates={};
      }catch(...) {convective_heat.diagnostic_rates={};envelope_heat.diagnostic_rates={};throw;}
    };
    std::ofstream extrapolation_log;
    if(richardson==1)extrapolation_log.open(work/"richardson.jsonl");
    const LifetimeExtrapolation assessment{hooks,options,atmosphere,nuclear,convective_heat,envelope_heat,
        static_cast<std::size_t>(threads),1e-5,.001,species_tolerance,extrapolation_log};
    if(richardson==1)hooks.assess_extrapolated=assessment;
    hooks.cpu_seconds=[&]{return double(std::clock()-cpu_start)/CLOCKS_PER_SEC;};
    hooks.terminal_failure=[](std::string_view reason) {
      return reason.find("radiative species boundary")!=std::string_view::npos;
    };
    hooks.attempted=[&](const EvolutionAttempt& attempt) {
      const auto& af=attempt.audits[0];const auto& a1=attempt.audits[1];const auto& a2=attempt.audits[2];
      attempts<<"{\"start_years\":"<<attempt.start_age/year<<",\"step_years\":"<<attempt.dt/year<<",\"converged\":"<<attempt.converged<<",\"audit_pass\":"<<attempt.audit_pass
        <<",\"accuracy_factor\":"<<attempt.accuracy_factor<<",\"tightened_after_trial\":"<<attempt.tightened_after_trial
        <<",\"accepted\":"<<attempt.accepted<<",\"error_norm\":"<<attempt.error_norm<<",\"message\":"<<std::quoted(attempt.message)
        <<",\"species_error\":["<<af.maximum_species_error<<','<<a1.maximum_species_error<<','<<a2.maximum_species_error
        <<"],\"mass_error_surface\":["<<af.mass_error_surface<<','<<a1.mass_error_surface<<','<<a2.mass_error_surface
        <<"],\"mass_roundoff_surface\":["<<af.mass_roundoff_surface<<','<<a1.mass_roundoff_surface<<','<<a2.mass_roundoff_surface
        <<"],\"source_error\":["<<af.source_error<<','<<a1.source_error<<','<<a2.source_error
        <<"],\"first_law\":["<<af.first_law<<','<<a1.first_law<<','<<a2.first_law
        <<"],\"held_boundary_faces\":["<<attempt.held_boundary_faces[0]<<','<<attempt.held_boundary_faces[1]<<','<<attempt.held_boundary_faces[2]
        <<"],\"held_boundary_margin\":["<<attempt.held_boundary_margin[0]<<','<<attempt.held_boundary_margin[1]<<','<<attempt.held_boundary_margin[2]<<"]}\n";attempts.flush();
    };
    if(lithium_on) {
      // A restart continues a sidecar history (complete or partial, as recorded);
      // without one it starts a new partial history at the restart age.
      const bool continued=!restart.empty() && read_lithium_sidecar(restart,state.model.age,lithium);
      if(!continued) {
        lithium=LithiumDiagnostic{};
        lithium.complete=restart.empty();lithium.origin_age=restart.empty()?0.:state.model.age;
        if(fully_convective(state.model,hooks.physics(state.model)))
          lithium.rate=lithium_rate(state.model,PPScreening::salpeter_van_horn,&lithium.omitted_cells);
        else {lithium.valid=false;lithium.invalid_age=state.model.age;}
      }
      write_lithium_sidecar((work/"seed.checkpoint").string(),state.model.age,lithium);
    }
    struct GroupCarry {MetalGroupSidecar groups;std::string log;};   // per trial path record for metal_group_energy in_step
    std::optional<MetalGroupFaces> group_faces;Model group_before;std::ofstream group_log;std::ofstream post_group_log;double post_group_mixing_energy=0,post_group_maximum_mass=0;std::size_t post_group_corrections=0;
    // Mix the element shares wherever the species solve mixes bulk metals.
    // Instantaneous regions are averaged by the group update itself.
    auto group_options_at=[&](const Model& m){auto o=group_options;o.threads=static_cast<std::size_t>(threads);
      const bool finite=mixing_mode!=ConvectiveMixing::instantaneous && !has_D(m);
      if(finger||finite){
        auto convective=std::make_shared<std::vector<double>>(finite?finite_mixing_conductances(m,hooks.physics(m)):std::vector<double>{});
        o.mixing_conductance=[&m,f=finger.get(),convective](std::size_t i){
          double G=convective->empty()?0.:(*convective)[i];
          if(f)G+=f->face(i,m.m[i],m.m[i+1],m.y[i],m.comp[i],m.y[i+1],m.comp[i+1]).mixing_conductance[2][2];
          return G;};}
      return o;};
    const auto homogenize_start=[&](std::vector<std::array<double,4>>* fractions) {
      if(!(central_T_drop>0) && !restart_homogenize)return;
      auto so=options;hooks.configure_step(state.model,so);
      if(central_T_drop>0) {
      const auto [a,b]=instantaneous_mixing_regions(state.model,hooks.physics(state.model),so).front();
      if(b-a>=2) {
      const auto h=homogenize_region(state.model,a,b,fractions,feedback_on,
          [&](double T,double rho,const Composition& c){return eos.eval(T,rho,c).E;});
      std::fprintf(stderr,"central homogeneous region: cells [%zu,%zu), mass fraction %.3e, maximum abundance change %.3e, "
        "fixed-structure material energy change %.3e erg (%.3e of L*1yr)%s\n",a,b,h.mass_fraction,h.maximum_abundance_change,
        h.energy_change_erg,h.energy_change_erg/(std::abs(state.model.y.back().L)*31557600.),h.zero_inert?", no inert metal":"");
      }}
      // Optional (restart_homogenize_instantaneous): a saved state is assessed with the raw instantaneous partition
      // AFTER the post-acceptance metal-group update. That update can turn a stratified, previously stable face
      // convective, so a new instantaneous region starts nonuniform although the next step would mix it at once.
      // Mix exactly those regions conservatively here, within hard mass and abundance bounds, and record each.
      if(restart_homogenize) {
        // Same bounded, transactional, contiguous mixing as the optional in-run post-group correction.
        const auto r=homogenize_nonuniform_regions(state.model,
            [&](const Model& m){return instantaneous_mixing_regions(m,hooks.physics(m),so);},fractions,feedback_on,
            [&](double T,double rho,const Composition& c){return eos.eval(T,rho,c).E;},
            restart_homogenize_mass,restart_homogenize_abundance);
        std::fprintf(stderr,"restart instantaneous-region mixing (startup-only import): %zu region(s), %zu pass(es), union mass fraction %.3e, "
          "maximum abundance change %.3e, fixed-structure material energy change %.3e erg (%.3e of L*1yr)\n",r.regions,r.passes,
          r.mass_fraction,r.maximum_abundance_change,r.energy_change_erg,r.energy_change_erg/(std::abs(state.model.y.back().L)*31557600.));
        std::ofstream receipt(work/"restart_homogenization.json");
        receipt<<std::setprecision(10)<<"{\"scope\":\"startup-only import\",\"regions\":"<<r.regions<<",\"passes\":"<<r.passes
          <<",\"mass_fraction\":"<<r.mass_fraction<<",\"maximum_abundance_change\":"<<r.maximum_abundance_change
          <<",\"energy_change_erg\":"<<r.energy_change_erg<<",\"energy_over_L_yr\":"<<r.energy_change_erg/(std::abs(state.model.y.back().L)*31557600.)<<"}\n";
      }
      // The saved seed and its group file must describe the same averaged state.
      write_checkpoint(work/"seed.checkpoint",state,selections,abundance_tolerance,identities);
    };
    if(groups_on) {
      MetalGroupFaceOptions fo;fo.inert=sidecar_inert_groups();fo.potential_correction=false;
      fo.minimum_temperature=minimum_temperature;group_options.minimum_temperature=minimum_temperature;
      group_faces.emplace(*original_material,collisions,fo);
      const bool continued=!restart.empty() && read_metal_group_sidecar(restart,state.model.age,state.model.size(),groups);
      if(!continued && !restart.empty() && feedback_on && group_start!="pattern")
        throw std::invalid_argument("metal_group_feedback restart requires <checkpoint>.groups; set metal_group_sidecar_start pattern to import a pre-feedback checkpoint explicitly");
      if(!continued) {
        const auto first=state.model.comp.front();bool homogeneous=true;
        for(const auto& c:state.model.comp)if(std::abs(c.Z()-first.Z())>1e-12*first.Z())homogeneous=false;
        if(!homogeneous && group_start!="pattern")
          throw std::invalid_argument("metal_group_sidecar: stratified start without a sidecar; set metal_group_sidecar_start pattern to accept a late start");
        groups=pattern_sidecar(state.model);
      }
      if(feedback_on)for(std::size_t i=0;i<state.model.size();++i)state.model.comp[i].inert_group_shares=groups.fraction[i];
      if(std::getenv("EMBER_ENERGY_TOTAL")) {
        const auto& m=state.model;const auto w=nodal_mass_weights(m);long double E=0,Om=0;
        for(std::size_t i=0;i<m.size();++i) {
          E+=(long double)w[i]*eos.eval(m.T(i),m.rho(i),m.comp[i]).E;
          Om-=(long double)w[i]*constants::G*m.m[i]/std::exp(m.y[i].lnr);
        }
        long double U=0;
        for(std::size_t i=0;i<m.size();++i) {
          const double A=eos.eval(300.,m.rho(i),m.comp[i]).cv,B=eos.eval(200.,m.rho(i),m.comp[i]).cv;
          const double n=std::clamp(std::log(A/B)/std::log(1.5),0.,4.),T=m.T(i);
          U+=(long double)w[i]*A*std::pow(T/300.,n)*T/(n+1);
        }
        std::fprintf(stderr,"THERMAL age=%.17g U=%.17Lg\n",m.age/year,U);
        if(std::getenv("EMBER_QUADRATURE")) {
          long double nodal=0,face=0;
          for(std::size_t i=0;i<m.size();++i)nodal+=(long double)w[i]*nuclear.eval(m.T(i),m.rho(i),m.comp[i]).eps;
          for(std::size_t i=0;i+1<m.size();++i)face+=(long double)energy_interval_mass(m,i)*nuclear.eval(m.T(i+1),m.rho(i+1),m.comp[i+1]).eps;
          const auto c0=nuclear.eval(m.T(0),m.rho(0),m.comp[0]).eps;
          std::fprintf(stderr,"QUAD nodal=%.10Le face=%.10Le face+centre=%.10Le L=%.10e central_eps=%.4e m0=%.4e\n",nodal,face,face+(long double)m.m[0]*c0,m.y.back().L,c0,m.m[0]);
        }
        std::fprintf(stderr,"ENERGY age=%.17g E=%.17Lg Omega=%.17Lg L=%.17g\n",m.age/year,E,Om,m.y.back().L);
        return 0;
      }
      if(const char* scan=std::getenv("EMBER_EOS_SCAN")) {
      std::istringstream list(scan);int node;const auto& m=state.model;
      while(list>>node) {
        const bool face=node<0;const std::size_t i=face?-node:node;
        const Composition c=face?mean_composition(m.comp[i],m.comp[i+1]):m.comp[i];
        const double rho=face?.5*(m.rho(i)+m.rho(i+1)):m.rho(i),T0=m.T(i);
        std::fprintf(stderr,"node %d rho=%.2f T0=%.1f X=%.5g Y3=%.3g Z=%.3g\n",node,rho,T0,c.X[0],c.X[1],c.Z());
        if(std::getenv("EMBER_EOS_SCAN_CV")) {
          std::fprintf(stderr," CVTAB");
          for(double t:{4.8,7.,10.,15.,25.,50.,100.,150.,200.,300.}){try{std::fprintf(stderr," %g:%.3e",t,eos.eval(t,rho,c).cv);}catch(const std::exception&){std::fprintf(stderr," %g:FAIL",t);}}
          std::fprintf(stderr,"\n");continue;
        }
        if(std::getenv("EMBER_EOS_SCAN_JAC")) {
          const auto r=eos.eval_with_derivatives(T0,rho,c);
          const double h=1e-4;
          const auto up=eos.eval(T0,rho*std::exp(h),c),dn=eos.eval(T0,rho*std::exp(-h),c);
          const auto ut=eos.eval(T0*std::exp(h),rho,c),dt=eos.eval(T0*std::exp(-h),rho,c);
          std::fprintf(stderr," JAC dE/dlnr ana %.6e num %.6e | P(1-chiT)/rho %.6e | chiR ana %.5f num %.5f | chiT ana %.4e num %.4e | cvT ana %.5e num %.5e\n",r.dE_dlnRho,(up.E-dn.E)/(2*h),r.state.P*(1-r.state.chiT)/rho,r.state.chiRho,std::log(up.P/dn.P)/(2*h),r.state.chiT,std::log(ut.P/dt.P)/(2*h),r.state.cv*T0,(ut.E-dt.E)/(2*h));
          continue;
        }
        if(std::getenv("EMBER_EOS_SCAN_RHO")) {
          for(double step:{1e-5,1e-7,1e-9}) {
            double prev=0,prev2=0;
            for(int k=-6;k<=6;++k) {
              const double r=rho*(1+k*step);const auto e=eos.eval(T0,r,c);const double lp=std::log(e.P);
              if(k>-5)std::fprintf(stderr," step %.0e k=%d second-diff lnP=%.3e E=%.10e S=%.8e\n",step,k,lp-2*prev+prev2,e.E,e.S);
              prev2=prev;prev=lp;
            }
          }
        }
        const char* fine_env=std::getenv("EMBER_EOS_SCAN_FINE");
        const std::vector<double> factors=fine_env?std::vector<double>{1.02,1.01,1.005,1.003,1.001,1.,.999,.997,.995,.99,.98}:std::vector<double>{1.3,1.15,1.05,1.,.97,.9,.8,.65,.5,.35,.2};
        for(double f:factors) {
          const double T=T0*f;
          try {std::fprintf(stderr," kappa(T=%.1f)=%.5e dlnk_dlnT=%.3f dlnk_dlnrho=%.3f\n",T,combined.eval(T,rho,c).kappa,combined.eval(T,rho,c).dlnk_dlnT,combined.eval(T,rho,c).dlnk_dlnRho);}catch(const std::exception& x){std::fprintf(stderr," kappa FAIL %s\n",x.what());}
          try {
            const auto e=eos.eval(T,rho,c),a=eos.eval(T*1.001,rho,c),b=eos.eval(T/1.001,rho,c);
            std::fprintf(stderr," T=%.0f s=%.4f P=%.5e E=%.7e cv=%.3e dE/dT=%.3e chiT=%.3e chiR=%.3f\n",T,eos.solid_fraction(T,rho,c),e.P,e.E,e.cv,(a.E-b.E)/(T*1.001-T/1.001),e.chiT,e.chiRho);
          }catch(const std::exception& x){std::fprintf(stderr," T=%.0f FAIL %s\n",T,x.what());}
        }
      }
      return 0;
    }
      homogenize_start(&groups.fraction);
      group_before=state.model;write_metal_group_sidecar((work/"seed.checkpoint").string(),groups);
      group_log.open(work/"metal_groups.jsonl",std::ios::app);group_log<<std::setprecision(10)
        <<"{\"start_years\":"<<state.model.age/year<<",\"continued\":"<<continued<<",\"homogeneous_start\":"<<(group_start=="mixed_only"||continued)
        <<",\"mobility\":"<<group_options.mobility<<",\"substeps\":"<<group_options.substeps<<",\"solid_mobility\":"<<group_options.solid_mobility<<",\"feedback\":"<<feedback_on<<",\"groups\":\"O Ne Fe residual\",\"heat_feedback\":false}\n";
    }
    if(!groups_on)homogenize_start(nullptr);
    hooks.accepted=[&](const EvolutionState&,double duration,double error) {
      if(lithium_on && duration>0)
        advance_lithium(lithium,state.model,hooks.physics(state.model),PPScreening::salpeter_van_horn,duration);
      // With post_group_instantaneous_mixing the history row follows the group update and correction, so the row,
      // latest.checkpoint and its .groups describe one model.
      if(!post_group_mixing || duration<=0)record(duration,error,guard);
      if(duration>0) {
        if(groups_on && group_in_step) {
          // Adopt the accepted second half's record (groups, cumulative accounting, log). No further update here.
          auto& carried=std::any_cast<GroupCarry&>(state.carry);
          groups=carried.groups;group_before=state.model;group_log<<carried.log;group_log.flush();carried.log.clear();
        }
        if(groups_on && !group_in_step) {
          const auto regions=[&]{auto so=options;hooks.configure_step(state.model,so);return instantaneous_mixing_regions(state.model,hooks.physics(state.model),so);}();
          const auto g=advance_metal_group_sidecar(groups,group_before,state.model,*group_faces,regions,
              [&](double T,double rho,const Composition& c){return selected_solid(T,rho,c)[0];},group_options_at(state.model));
          double share_energy=0;
          if(feedback_on) {
            // Fixed-structure energy change of the share update: sum dm [E(T,rho,new shares) - E(T,rho,old shares)].
            const auto w=nodal_mass_weights(state.model);
            for(std::size_t i=0;i<state.model.size();++i) {
              auto c=state.model.comp[i];const double T=state.model.T(i),rho=state.model.rho(i);
              const double before=eos.eval(T,rho,c).E;c.inert_group_shares=groups.fraction[i];
              const double after=eos.eval(T,rho,c).E;share_energy+=w[i]*(after-before);
              state.model.comp[i].inert_group_shares=groups.fraction[i];
            }
            groups.share_energy+=share_energy;
          }
          groups.radiated+=duration*.5*(state.model.y.back().L+group_before.y.back().L);
          group_before=state.model;
          group_log<<"{\"years\":"<<state.model.age/year<<",\"step_years\":"<<duration/year<<",\"heat_rate\":"<<g.heat_rate
            <<",\"heat_over_L\":"<<g.heat_rate/state.model.y.back().L<<",\"cumulative_heat\":"<<groups.heat
            <<",\"bulk_closure\":"<<g.bulk_closure<<",\"share_energy_jump_erg\":"<<share_energy<<",\"share_energy_over_Ldt\":"<<share_energy/(state.model.y.back().L*duration)
            <<",\"cumulative_share_energy_erg\":"<<groups.share_energy<<",\"cumulative_radiated_erg\":"<<groups.radiated
            <<",\"max_normalization\":"<<g.max_normalization<<",\"inventory_change\":["<<g.inventory_change[0]<<','<<g.inventory_change[1]<<','
            <<g.inventory_change[2]<<','<<g.inventory_change[3]<<"],\"faces\":{\"active\":"<<g.active_faces<<",\"solid\":"<<g.solid_faces
            <<",\"cold\":"<<g.cold_faces<<",\"failed\":"<<g.failed_faces<<",\"sg\":"<<g.sg_faces<<",\"drained\":"<<g.drained_faces<<",\"donor\":"<<g.donor_faces<<",\"mixing\":"<<g.mixing_faces<<"},\"centre\":["<<g.centre_O<<','
            <<g.centre_Ne<<','<<g.centre_Fe<<"]}\n";group_log.flush();
        }
        if(post_group_mixing && groups_on && feedback_on && !group_in_step) {
          // The group update can make a Ledoux-stabilized face unstable after this state was assessed. Mix the
          // resulting nonuniform instantaneous regions (contiguously, bounded, transactionally: an explicit
          // approximation, not a semiconvective rate) so the saved state, a restart and the next assessment agree.
          auto so=options;hooks.configure_step(state.model,so);
          const auto r=homogenize_nonuniform_regions(state.model,
              [&](const Model& m){return instantaneous_mixing_regions(m,hooks.physics(m),so);},&groups.fraction,true,
              [&](double T,double rho,const Composition& c){return eos.eval(T,rho,c).E;},post_group_mass,post_group_abundance);
          if(r.regions) {
            ++post_group_corrections;post_group_mixing_energy+=r.energy_change_erg;
            post_group_maximum_mass=std::max(post_group_maximum_mass,r.mass_fraction);
            group_before=state.model;
          }
          if(!post_group_log.is_open())post_group_log.open(work/"post_group_mixing.jsonl",std::ios::app);
          post_group_log<<std::setprecision(10)<<"{\"years\":"<<state.model.age/year<<",\"regions\":"<<r.regions<<",\"passes\":"<<r.passes
            <<",\"union_mass_fraction\":"<<r.mass_fraction<<",\"maximum_abundance_change\":"<<r.maximum_abundance_change
            <<",\"energy_change_erg\":"<<r.energy_change_erg<<",\"energy_over_Ldt\":"<<r.energy_change_erg/(state.model.y.back().L*duration)
            <<",\"corrections\":"<<post_group_corrections<<",\"cumulative_energy_erg\":"<<post_group_mixing_energy
            <<",\"largest_union_mass_fraction\":"<<post_group_maximum_mass<<"}\n";post_group_log.flush();
        }
        // Finish every composition update before replacing the saved model.
        // Retain a complete earlier generation in case execution stops between
        // the separate file renames; a mismatched pair is never repaired by
        // changing its age or borrowing another model's group abundances.
        const auto pending=work/"pending.checkpoint",latest=work/"latest.checkpoint";
        write_checkpoint(pending,state,selections,abundance_tolerance,identities);
        if(groups_on)write_metal_group_sidecar(pending.string(),groups);
        if(lithium_on)write_lithium_sidecar(pending.string(),state.model.age,lithium);
        const auto previous_source=fs::exists(latest)?latest:work/"seed.checkpoint";
        std::vector<std::string> suffixes{""};
        if(groups_on)suffixes.push_back(".groups");
        if(lithium_on)suffixes.push_back(".lithium");
        for(const auto& suffix:suffixes)
          fs::copy_file(previous_source.string()+suffix,(work/"previous.checkpoint").string()+suffix,fs::copy_options::overwrite_existing);
        for(const auto& suffix:suffixes)fs::rename(pending.string()+suffix,latest.string()+suffix);
        if(post_group_mixing)record(duration,error,guard);
        std::cerr<<std::setprecision(4)<<"age="<<state.model.age/year<<" yr; step error="<<error<<"; accepted="<<state.accepted<<'\n';
      }
    };
    // Offline mode: replay the group sidecar over saved accepted-step snapshots with this driver's exact EOS,
    // collision, phase-solid and mixing-region objects. EMBER_SIDECAR_REPLAY="<snapdir>|<start.checkpoint>|<out prefix>".
    if(const char* replay=std::getenv("EMBER_SIDECAR_REPLAY"); replay && groups_on) {
      std::string spec=replay;const auto p1=spec.find('|'),p2=spec.find('|',p1+1);
      const fs::path snapdir=spec.substr(0,p1),start=spec.substr(p1+1,p2-p1-1);const std::string pre=spec.substr(p2+1);
      auto load_model=[&](const fs::path& path){std::ifstream in(path);std::vector<std::string> L;std::string s;while(std::getline(in,s))L.push_back(s);
        const auto k0=9+std::stoul(L[8]);std::istringstream head(L[k0]);std::size_t n;double Mstar,age;head>>n>>Mstar>>age;
        Model x;x.age=age;x.luminosity_grid=LuminosityGrid::volume_faces;
        for(std::size_t i=0;i<n;++i){std::istringstream row(L[k0+1+i]);int basis,inv;double mm;Point y;
          row>>mm>>y.lnr>>y.lnrho>>y.lnT>>y.L>>basis>>inv;Composition c;c.basis=AbundanceBasis(basis);c.metal_inventory=MetalInventory(inv);
          for(auto& v:c.X)row>>v;CNAbundances cn{};for(auto& v:cn)row>>v;c.cn_molality=cn;c.cn_mass_convention=CNMassConvention::explicit_metal_mass;
          x.m.push_back(mm);x.y.push_back(y);x.comp.push_back(c);}
        x.M=state.model.M;x.envelope_mass=state.model.envelope_mass;if(x.m.back()!=state.model.m.back())throw std::runtime_error("sidecar replay: mesh differs from the restart model");return x;};
      std::vector<fs::path> files;for(auto& e:fs::directory_iterator(snapdir))if(e.path().extension()==".checkpoint")files.push_back(e.path());
      std::sort(files.begin(),files.end(),[](auto& a,auto& b){return std::stod(a.filename().stem().string())<std::stod(b.filename().stem().string());});
      Model before=load_model(start);MetalGroupSidecar sc;
      if(!read_metal_group_sidecar(start.string(),before.age,before.size(),sc))throw std::runtime_error("sidecar replay: start sidecar missing");
      std::ofstream log(pre+".jsonl");log<<std::setprecision(10);std::size_t n=0;
      for(const auto& f:files){Model after=load_model(f);if(!(after.age>before.age))continue;
        const auto regions=[&]{auto so=options;hooks.configure_step(after,so);return instantaneous_mixing_regions(after,hooks.physics(after),so);}();
        const auto g=advance_metal_group_sidecar(sc,before,after,*group_faces,regions,
            [&](double T,double rho,const Composition& c){return selected_solid(T,rho,c)[0];},group_options_at(after));
        log<<"{\"years\":"<<after.age/year<<",\"step_years\":"<<(after.age-before.age)/year<<",\"L\":"<<after.y.back().L<<",\"heat_rate\":"<<g.heat_rate
           <<",\"cumulative_heat\":"<<sc.heat<<",\"max_normalization\":"<<g.max_normalization<<",\"relative_flux_g\":"<<g.relative_flux<<",\"donor_flux_g\":"<<g.donor_flux<<",\"donor_max_g\":"<<g.donor_max_q<<",\"bulk_closure\":"<<g.bulk_closure
           <<",\"inventory_change\":["<<g.inventory_change[0]<<','<<g.inventory_change[1]<<','<<g.inventory_change[2]<<','<<g.inventory_change[3]
           <<"],\"faces\":{\"active\":"<<g.active_faces<<",\"solid\":"<<g.solid_faces<<",\"cold\":"<<g.cold_faces<<",\"failed\":"<<g.failed_faces
           <<",\"sg\":"<<g.sg_faces<<",\"drained\":"<<g.drained_faces<<",\"donor\":"<<g.donor_faces<<"},\"regions\":"<<regions.size()<<"}\n";log.flush();
        write_metal_group_sidecar(pre+"_"+std::to_string(n++)+"_"+f.filename().stem().string(),sc);
        before=std::move(after);}
      std::cerr<<"sidecar replay complete: "<<n<<" steps\n";return 0;
    }
    if(const char* probe_path=std::getenv("EMBER_CORE_CONDUCTION_PROBE")) {
      const auto& m=state.model;const auto weights=nodal_mass_weights(m);
      convective_heat.diagnostic_rates=state.metal_heat_rates;envelope_heat.diagnostic_rates=state.metal_heat_rates;
      const auto& probe_physics=hooks.physics(m);const auto* transport=probe_physics.microscopic;
      if(!transport)throw std::runtime_error("conduction probe requires microscopic transport");
      std::ofstream out(probe_path);out<<std::setprecision(17)
        <<"node,q,rho,T,cv,conductivity,thermal_resistance_delay_years,mass_residual,pressure_residual,temperature_residual\n";
      long double capacity=0,delay=0;
      for(std::size_t i=0;i<m.size();++i) {
        const auto e=eos.eval(m.T(i),m.rho(i),m.comp[i]);
        capacity+=weights[i]*e.cv;
        double k=0;
        std::array<double,4> f{};
        if(i+1<m.size()) {
          k=microscopic_heat(*transport,i,m.m[i],m.m[i+1],m.y[i],m.comp[i],m.y[i+1],m.comp[i+1],false).conductivity;
          const double face_radius=.5*(m.r(i)+m.r(i+1)),dr=m.r(i+1)-m.r(i);
          if(k>0)delay+=capacity*dr/(4*M_PI*face_radius*face_radius*k);
          else delay=std::numeric_limits<double>::infinity();
          f=zone_equations(m,i,probe_physics,0.);
          for(double& v:f)v*=m.m[i+1]-m.m[i];
        }
        out<<i<<','<<m.m[i]/m.M<<','<<m.rho(i)<<','<<m.T(i)<<','<<e.cv<<','<<k<<','<<double(delay)/year
          <<','<<f[0]<<','<<f[1]<<','<<f[3]<<'\n';
      }
      std::cerr<<"conduction probe complete; no evolution\n";return 0;
    }
    if(group_in_step) {
      if(!groups_on || !feedback_on)throw std::invalid_argument("metal_group_energy in_step requires the group sidecar with feedback");
      if(control.richardson_extrapolation)throw std::invalid_argument("metal_group_energy in_step requires richardson_extrapolation 0");
      state.carry=GroupCarry{groups,{}};
      hooks.after_solve=[&](const Model& start,const std::any& in,EvolutionStep& st,double dt,std::any& out)->std::string {
        GroupCarry c=std::any_cast<const GroupCarry&>(in);   // this path's own copy; h2 inherits h1's pending log
        Model& m=st.model;const std::size_t n=m.size();
        const auto regions=[&]{auto so=options;hooks.configure_step(m,so);return instantaneous_mixing_regions(m,hooks.physics(m),so);}();
        std::vector<bool> mixed_faces(n-1,false);
        const auto remember_mixing=[&](const MixingRegions& partition) {
          for(const auto [begin,end]:partition)for(std::size_t i=begin;i+1<end;++i)mixed_faces[i]=true;
        };
        remember_mixing(regions);
        const auto initial_composition=m.comp;
        std::vector<double> E0(n),P0(n),lnT0(n);
        for(std::size_t i=0;i<n;++i){const auto e=eos.eval(m.T(i),m.rho(i),m.comp[i]);E0[i]=e.E;P0[i]=e.P;lnT0[i]=m.y[i].lnT;}
        const auto g=advance_metal_group_sidecar(c.groups,start,m,*group_faces,regions,
            [&](double T,double rho,const Composition& x){return selected_solid(T,rho,x)[0];},group_options_at(m));
        const auto w=nodal_mass_weights(m);double share_energy=0;
        for(std::size_t i=0;i<n;++i) {
          auto x=m.comp[i];x.inert_group_shares=c.groups.fraction[i];
          share_energy+=w[i]*(eos.eval(m.T(i),m.rho(i),x).E-E0[i]);m.comp[i].inert_group_shares=c.groups.fraction[i];
        }
        c.groups.share_energy+=share_energy;c.groups.radiated+=dt*.5*(m.y.back().L+start.y.back().L);
        if(group_thermal_energy) {
          // Reuse the original interval's energy equation with the updated
          // group EOS. Conduction, pressure work and surface cooling respond
          // together; no fixed-density cell temperature projection is used.
          const Model before=m;
          auto completed=complete_thermal_step(start,st,hooks.physics(start),atmosphere,dt,options.relaxation);
          if(!completed.converged)return completed.message;
          double max_dlnT=0,max_dlnP=0,max_dlnRho=0;
          for(std::size_t i=0;i<n;++i) {
            max_dlnT=std::max(max_dlnT,std::abs(completed.model.y[i].lnT-before.y[i].lnT));
            max_dlnRho=std::max(max_dlnRho,std::abs(completed.model.y[i].lnrho-before.y[i].lnrho));
            const auto e=eos.eval(completed.model.T(i),completed.model.rho(i),completed.model.comp[i]);
            max_dlnP=std::max(max_dlnP,std::abs(std::log(e.P/P0[i])));
          }
          if(max_dlnT>group_energy_guard)return "thermal group completion: temperature change exceeds guard";
          c.groups.radiated+=dt*.5*(completed.model.y.back().L-before.y.back().L);
          // The controller repeats the complete source/inventory audit after
          // this return, using these recomputed powers and final structure.
          std::ostringstream log;log<<std::setprecision(10)<<"{\"years\":"<<completed.model.age/year
            <<",\"step_years\":"<<dt/year<<",\"in_step\":1,\"mode\":\"thermal_structure_completion\""
            <<",\"heat_rate\":"<<g.heat_rate<<",\"bulk_closure\":"<<g.bulk_closure
            <<",\"share_energy_jump_erg\":"<<share_energy<<",\"jump_over_Ldt\":"<<share_energy/(completed.model.y.back().L*dt)
            <<",\"first_law\":"<<completed.luminosity_balance<<",\"structure_residual\":"<<completed.residual
            <<",\"structure_correction\":"<<completed.correction<<",\"max_dlnT\":"<<max_dlnT
            <<",\"max_dlnRho\":"<<max_dlnRho<<",\"max_dlnP\":"<<max_dlnP
            <<",\"cumulative_share_energy_erg\":"<<c.groups.share_energy
            <<",\"cumulative_radiated_erg\":"<<c.groups.radiated<<"}\n";
          c.log+=log.str();st=std::move(completed);out=std::move(c);return "";
        }
        double mixed_energy=0,mixed_mass=0;std::size_t mixed=0;
        std::vector<bool> mixed_cells(n,false);
        const auto ulp=[](double x){return std::nextafter(std::abs(x),std::numeric_limits<double>::infinity())-std::abs(x);};
        long double jump=0,residual=0,scale=0;double max_dlnT=0,max_dlnP=0,max_node=0,max_flux_change=0;std::size_t worst=0,newton=0;
        bool stable=false;std::size_t closure_passes=0;
        // A temperature correction can move a convective boundary. Reclose
        // composition and energy together, retaining the original inventory.
        for(;closure_passes<8;++closure_passes) {
        if(post_group_mixing) {
          auto so=options;hooks.configure_step(m,so);
          const auto r=homogenize_nonuniform_regions(m,[&](const Model& x){
              const auto partition=instantaneous_mixing_regions(x,hooks.physics(x),so);
              remember_mixing(partition);return partition;},
              &c.groups.fraction,true,[&](double T,double rho,const Composition& x){return eos.eval(T,rho,x).E;},post_group_mass,post_group_abundance,64,group_mixed_energy);
          mixed+=r.regions;mixed_energy+=r.energy_change_erg;
          for(const auto i:r.touched_cells)mixed_cells[i]=true;
          long double mixed_weight=0;
          for(std::size_t i=0;i<n;++i)if(mixed_cells[i])mixed_weight+=w[i];
          mixed_mass=double(mixed_weight/m.M);
          if(mixed_mass>post_group_mass)return "metal group energy: cumulative mixing mass bound exceeded";
        }
        // Energy-conserving completion at fixed density of the whole between-solve composition change.
        jump=0;residual=0;scale=0;max_dlnT=0;max_dlnP=0;max_node=0;max_flux_change=0;
        std::vector<double> offsets(n,0);
        if(group_mixed_energy) {
          // The same instantaneous regions that exchange composition may
          // exchange heat. Conserve their total internal energy at fixed
          // density, preserving each region's existing temperature shape.
          // Singleton regions retain the local energy-conserving update.
          for(std::size_t begin=0;begin<n;) {
            std::size_t end=begin+1;while(end<n && mixed_faces[end-1])++end;
            std::size_t iterations=0;double offset=0;
            try {
              offset=detail::thermal_root(0.,[&](double shift) {
                long double energy=0,heat=0,roundoff=0,region_mass=0;
                for(std::size_t i=begin;i<end;++i) {
                  const double T=std::exp(m.y[i].lnT+shift);const auto e=eos.eval(T,m.rho(i),m.comp[i]);
                  energy+=w[i]*(e.E-E0[i]);heat+=w[i]*e.cv*T;
                  roundoff+=64*w[i]*(ulp(e.E)+ulp(E0[i]));
                  region_mass+=w[i];
                }
                // Resolve the projection well below the stellar interval's
                // 2e-5 radiated-energy audit, without demanding sub-EOS noise
                // in every cell. The independent total thermal audit remains.
                const double budget=1e-7*m.y.back().L*dt*double(region_mass)/m.M;
                return detail::ThermalResidual{double(energy),double(heat),double(1e-10*heat+roundoff)+budget};
              },&iterations);
            }catch(const std::exception& error) {
              return "metal group energy: region ["+std::to_string(begin)+","+std::to_string(end)+"): "+error.what();
            }
            newton=std::max(newton,iterations);
            if(std::abs(offset)>group_energy_guard) {
              std::ostringstream reason;reason<<std::setprecision(6)<<"metal group energy: region ["
                <<begin<<','<<end<<") temperature change "<<offset<<" exceeds guard "<<group_energy_guard;
              return reason.str();
            }
            for(std::size_t i=begin;i<end;++i)offsets[i]=offset;
            begin=end;
          }
        }
        for(std::size_t i=0;i<n;++i) {
          const double rho=m.rho(i),target=E0[i];double lnT=m.y[i].lnT;auto e=eos.eval(std::exp(lnT),rho,m.comp[i]);jump+=w[i]*(e.E-target);
          std::size_t it=0;
          try {
            if(group_mixed_energy)lnT+=offsets[i];
            else lnT=detail::temperature_at_thermal_energy(eos,m.comp[i],rho,rho,target,lnT,
                1e-12*e.cv*std::exp(lnT),&it);
            e=eos.eval(std::exp(lnT),rho,m.comp[i]);
          } catch(const std::exception& error) {
            return "metal group energy: node "+std::to_string(i)+": "+error.what();
          }
          const double dlnT=lnT-lnT0[i],thermal=e.cv*std::exp(lnT);
          if(!(thermal>0) || !std::isfinite(e.E)
              || (!group_mixed_energy && !(std::abs(e.E-target)<=1e-12*thermal+64*(ulp(e.E)+ulp(target)))))
            return "metal group energy: temperature solve did not converge at node "+std::to_string(i);
          if(std::abs(dlnT)>group_energy_guard) {
            std::ostringstream reason;reason<<std::setprecision(4)<<"metal group energy: node "<<i<<" temperature change "<<dlnT<<" exceeds guard "<<group_energy_guard;
            return reason.str();
          }
          m.y[i].lnT=lnT;residual+=w[i]*(e.E-target);scale+=w[i]*thermal;max_node=std::max(max_node,std::abs(e.E-target)/thermal);
          max_flux_change=std::max(max_flux_change,std::abs(double(residual))/(dt*m.y.back().L));
          newton=std::max(newton,it);if(std::abs(dlnT)>max_dlnT){max_dlnT=std::abs(dlnT);worst=i;}
          max_dlnP=std::max(max_dlnP,std::abs(std::log(e.P/P0[i])));
        }
        // Independent audit of the composition/energy stage (the evolution solve was audited before this stage).
        if(!(std::abs(double(residual/scale))<=1e-10))return "metal group energy: stage residual "+std::to_string(double(residual/scale))+" of thermal energy";
        if(!(std::abs(double(residual)/(m.y.back().L*dt))<=1e-6)) {
          std::ostringstream reason;reason<<std::setprecision(9)<<"metal group energy: stage residual "
            <<double(residual)/(m.y.back().L*dt)<<" exceeds 1e-6 of radiated energy";
          return reason.str();
        }
        stable=true;
        if(post_group_mixing && group_mixed_energy) {
          auto so=options;hooks.configure_step(m,so);
          const auto partition=instantaneous_mixing_regions(m,hooks.physics(m),so);
          remember_mixing(partition);
          for(const auto [begin,end]:partition)for(std::size_t i=begin+1;i<end;++i)
            if(m.comp[i]!=m.comp[begin])stable=false;
        }
        if(stable)break;
        }
        if(!stable)return "metal group energy: mixing and temperature did not reach a common partition";
        jump=0;
        for(std::size_t i=0;i<n;++i) {
          const auto before=metal_cn_abundances(initial_composition[i]),after=metal_cn_abundances(m.comp[i]);
          double change=0;
          for(std::size_t k=0;k<before.size();++k)change=std::max(change,std::abs(after[k]-before[k]));
          if(initial_composition[i].inert_group_shares && m.comp[i].inert_group_shares)
            for(std::size_t k=0;k<4;++k)change=std::max(change,std::abs(
                after[5]*(*m.comp[i].inert_group_shares)[k]-before[5]*(*initial_composition[i].inert_group_shares)[k]));
          if(change>post_group_abundance)return "metal group energy: cumulative composition change exceeds bound";
          jump+=w[i]*(eos.eval(std::exp(lnT0[i]),m.rho(i),m.comp[i]).E-E0[i]);
        }
        std::ostringstream log;log<<std::setprecision(10)<<"{\"years\":"<<m.age/year<<",\"step_years\":"<<dt/year<<",\"in_step\":1"
          <<",\"heat_rate\":"<<g.heat_rate<<",\"bulk_closure\":"<<g.bulk_closure<<",\"share_energy_jump_erg\":"<<share_energy
          <<",\"mixed_regions\":"<<mixed<<",\"mixed_energy_erg\":"<<mixed_energy<<",\"mixed_mass_fraction\":"<<mixed_mass
          <<",\"thermal_mixing_passes\":"<<closure_passes+1
          <<",\"net_update_energy_jump_erg\":"<<double(jump)<<",\"jump_over_Ldt\":"<<double(jump)/(m.y.back().L*dt)
          <<",\"residual_over_thermal\":"<<double(residual/scale)<<",\"residual_over_Ldt\":"<<double(residual)/(m.y.back().L*dt)
          <<(group_mixed_energy?",\"max_node_redistribution_over_cvT\":":",\"max_node_residual_over_cvT\":")<<max_node
          <<",\"max_dlnT\":"<<max_dlnT<<",\"worst_node\":"<<worst<<",\"max_dlnP\":"<<max_dlnP<<",\"max_newton\":"<<newton
          <<",\"maximum_redistribution_flux_over_L\":"<<max_flux_change
          <<",\"cumulative_share_energy_erg\":"<<c.groups.share_energy<<",\"cumulative_radiated_erg\":"<<c.groups.radiated<<"}\n";
        c.log+=log.str();out=std::move(c);return "";
      };
    }
    const auto outcome=ember::evolve(state,atmosphere,control,hooks);
    if(cool_conduction) {
      std::ofstream out(work/"conduction_low_T_continuation.json");
      out<<std::setprecision(17)<<"{\"evaluations\":"<<cool_conduction->evaluations()<<",\"min_kappa_cond\":";
      if(cool_conduction->evaluations())out<<cool_conduction->minimum_opacity();else out<<"null";
      out<<"}\n";
    }
    if(low_dense_max_logR>0) {
      const auto& rec=*source_radiation->cool_dense_record();std::ofstream out(work/"opacity_dense_continuation.json");
      out<<std::setprecision(17)<<"{\"evaluations\":"<<rec.evaluations.load()<<",\"max_logR\":";
      if(rec.evaluations.load())out<<rec.max_logR.load();else out<<"null";
      out<<",\"min_kappa_P_over_T4\":";
      if(rec.evaluations.load())out<<rec.min_kP_over_T4.load();else out<<"null";
      out<<",\"note\":\"Includes trial states. Pressure estimate assumes ideal gas with mu=2.33; not a rigorous opacity bound.\"}\n";
    }
    {
      std::ofstream out(work/"envelope_approximation.json");
      out<<std::setprecision(17)<<"{\"maximum_base_T_K\":"<<envelope_maximum_base_T
        <<",\"thermal_fraction_limit\":"<<envelope_thermal_limit
        <<",\"pure_h_radiative_assessments\":"<<pure_h_radiative_assessments
        <<",\"pure_h_maximum_trace_bound_g\":"<<pure_h_maximum_trace_bound
        <<",\"maximum_thermal_fraction\":"<<envelope_maximum_thermal_fraction
        <<",\"maximum_nuclear_fraction\":"<<envelope_maximum_nuclear_fraction<<"}\n";
    }
    if(native_envelope) {
      std::ofstream diagnostic(work/"envelope_evaluations.json");diagnostic<<std::setprecision(17)
        <<"{\"jacobian_radius\":"<<envelope_jacobian_radius
        <<",\"integrations\":"<<native_envelope->integrations()
        <<",\"exact_values_reused\":"<<native_envelope->values_reused()
        <<",\"jacobians_computed\":"<<native_envelope->jacobian_computed()
        <<",\"jacobians_reused\":"<<native_envelope->jacobian_reused()<<",\"automatic_rk4\":"<<native_envelope->automatic_rk4()<<",\"automatic_sdirk2_fallbacks\":"<<native_envelope->automatic_fallbacks()<<"}\n";
    }
    if(envelope_radiation) {
      std::ofstream diagnostic(work/"conductive_envelope_opacity.json");diagnostic<<std::setprecision(17)
        <<"{\"evaluations\":"<<envelope_radiation->continued_evaluations()
        <<",\"maximum_transport_uncertainty\":"<<envelope_radiation->maximum_transport_uncertainty()
        <<",\"opacity_scale\":"<<envelope_opacity_scale<<"}\n";
    }
    if(cutoff_radiation) {
      std::ofstream diagnostic(work/"plasma_cutoff_opacity.json");diagnostic<<std::setprecision(17)
        <<"{\"blended_evaluations\":"<<cutoff_radiation->blended_evaluations()
        <<",\"cutoff_evaluations\":"<<cutoff_radiation->cutoff_evaluations()
        <<",\"base_opacity\":"<<plasma_cutoff_base<<"}\n";
    }
    if(continued_radiation) {
      std::ofstream diagnostic(work/"conductive_opacity.json");diagnostic<<std::setprecision(17)
        <<"{\"evaluations\":"<<continued_radiation->continued_evaluations()
        <<",\"maximum_relative_transport_uncertainty\":"
        <<continued_radiation->maximum_transport_uncertainty()<<",\"opacity_scale\":"<<conductive_opacity_scale<<"}\n";
    }
    if(finger && (viscosity_hold==1 || viscosity_scale!=1)) {
      std::ofstream diagnostic(work/"fingering_viscosity.json");diagnostic<<std::setprecision(17)
        <<"{\"held_evaluations\":"<<finger->held_viscosity_evaluations()
        <<",\"maximum_held_gamma\":"<<finger->maximum_held_gamma()<<",\"scale\":"<<viscosity_scale<<"}\n";
    }
    if(finger && fingering_jacobian_reuse>0) {
      std::ofstream diagnostic(work/"fingering_jacobian_reuse.json");diagnostic<<std::setprecision(17)
        <<"{\"relative\":"<<fingering_jacobian_reuse<<",\"reused\":"<<finger->jacobian_reuse_hits()
        <<",\"formed\":"<<finger->jacobian_reuse_formed()<<"}\n";
    }
    std::cerr<<"species derivative refreshes "<<metal_species_derivative_refreshes()<<'\n';
    if(richardson==1)std::cerr<<"Richardson accepted "<<outcome.richardson_accepted
      <<", declined "<<outcome.richardson_declined<<'\n';
    if(eos_radius>0 || buoyancy_spacing>0 || screening_spacing>0) {
      const auto e=microscopic.eos_reuse_statistics();const auto b=composition_buoyancy_reuse_statistics();
      std::ofstream out(work/"response_reuse.json");out<<std::setprecision(17)
        <<"{\"eos_radius\":"<<eos_radius<<",\"eos_hits\":"<<e.hits<<",\"eos_exact\":"<<e.exact
        <<",\"eos_verified\":"<<e.verified<<",\"worst_potential\":"<<e.worst_potential<<",\"worst_enthalpy\":"<<e.worst_enthalpy
        <<",\"buoyancy_spacing\":"<<buoyancy_spacing<<",\"buoyancy_hits\":"<<b.hits<<",\"buoyancy_exact\":"<<b.exact
        <<",\"buoyancy_verified\":"<<b.verified<<",\"worst_absolute_B_error\":"<<b.worst_absolute_B_error
        <<",\"screening_spacing\":"<<screening_spacing<<"}\n";
    }
    if(collision_reuse) {
      const auto stats=collision_reuse->statistics();
      std::ofstream reuse_report(work/"collision_reuse.json");reuse_report<<std::setprecision(17)
        <<"{\"radius\":"<<collision_radius<<",\"hits\":"<<stats.hits<<",\"exact\":"<<stats.misses
        <<",\"verified\":"<<stats.verified<<",\"maximum_coefficient_group_relative_error\":"<<stats.worst_relative_error<<"}\n";
    }
    const auto& stop=outcome.stop_reason;const bool reached=outcome.requested_age_reached;
    const auto accepted_here=outcome.accepted_this_invocation;
    write_checkpoint(work/"final.checkpoint",state,selections,abundance_tolerance,identities);
    if(groups_on)write_metal_group_sidecar((work/"final.checkpoint").string(),groups);
    if(groups_on){const auto st=group_correction_reuse_statistics();std::ofstream(work/"group_correction_reuse.json")<<std::setprecision(10)
      <<"{\"hits\":"<<st.hits<<",\"exact\":"<<st.exact<<",\"worst_value_error\":"<<st.worst_value_error<<",\"worst_dlnrho_error\":"<<st.worst_pressure_error<<"}\n";}
    if(lithium_on) {
      write_lithium_sidecar((work/"final.checkpoint").string(),state.model.age,lithium);
      std::ofstream out(work/"lithium.json");out<<std::setprecision(17)
        <<"{\"reaction\":\"7Li(p,alpha)4He; S(E)=53+213E-336E^2 keV b, E in MeV (Lamia et al. 2012, eq. 5); Salpeter--Van Horn screening\""
        <<",\"final_log_ratio\":"<<lithium.log_ratio<<",\"max_step_depletion\":"<<lithium.max_step_depletion
        <<",\"max_rate_change\":"<<lithium.max_rate_change<<",\"omitted_cells\":"<<lithium.omitted_cells
        <<",\"complete_history\":"<<lithium.complete<<",\"origin_age_years\":"<<lithium.origin_age/year
        <<",\"valid_fully_convective\":"<<lithium.valid
        <<",\"invalid_age_years\":"<<(lithium.valid?-1:lithium.invalid_age/year)
        <<",\"scope\":\"single whole-star reservoir; valid only while fully convective\"}\n";
    }
    std::ofstream report(work/"report.json");report<<std::setprecision(17)
      <<"{\"requested_age_reached\":"<<reached<<",\"age_years\":"<<state.model.age/year<<",\"accepted_this_invocation\":"<<accepted_here
      <<",\"accepted_total\":"<<state.accepted<<",\"rejected_total\":"<<state.rejected<<",\"stop_reason\":"<<std::quoted(stop)
      <<",\"cpu_seconds\":"<<double(std::clock()-cpu_start)/CLOCKS_PER_SEC
      <<",\"wall_seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-wall_start).count()
      <<",\"full_production_track_validated\":false,\"scope\":\"Common driver under integration; cool microscopic transport and atmosphere corridor unfinished\"}\n";
    std::cout<<std::setprecision(4)<<"Saved age "<<state.model.age/year<<" yr: "<<stop<<'\n';
    return reached || stop=="accepted-step budget" || stop=="CPU budget"?0:1;
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
} // namespace ember::driver

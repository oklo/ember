#include "ember/eos_variable_metal.hpp"
#include "ember/constants.hpp"
#include "ember/ion_quantum.hpp"
#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <optional>

using namespace ember;
namespace {
int failures=0;
void check(bool ok,const char* name,double value=0) {
  failures+=!ok;std::printf("[%s] %s (%.10g)\n",ok?"PASS":"FAIL",name,value);
}
template<class F>bool throws(F f){try{f();}catch(const std::exception&){return true;}return false;}
Composition composition(double H,double Y3,double Z) {
  auto c=solar_scaled(H,Z);c.basis=AbundanceBasis::baryon_mass;
  c.metal_inventory=MetalInventory::gs98;c.X[1]=Y3;c.X[2]-=Y3;return c;
}
double coefficient(double u,double v,double Z,bool cubic) {
  return constants::R_gas*(1+u+.3*v+(cubic?.7*Z+.4*Z*Z+.2*Z*Z*Z:std::exp(2*Z)));
}
// A thermodynamically regular manufactured potential with known pressure
// and energy. Non-polynomial Z dependence exercises joins independently of
// the cubic-reproduction check. The final source plane can be fully masked.
void fixture(const std::filesystem::path& dir,bool cubic,bool masked,std::size_t first_masked=4,bool gap=false,bool isotope_mask=false) {
  std::filesystem::create_directories(dir);
  const std::array<double,6> zs{0,.005,.02,.04,.16,.3};
  const std::array<double,4> us{0,.25,.7,1};
  const std::array<double,3> vs{0,.2,1};
  for(std::size_t iz=0;iz<zs.size();++iz)for(std::size_t iu=0;iu<us.size();++iu)
    for(std::size_t iv=0;iv<vs.size();++iv) {
      std::ofstream f(dir/(std::to_string(iz)+"-"+std::to_string(iu)+"-"+std::to_string(iv)+".dat"));
      f<<std::setprecision(17)<<"EMBER_HELMHOLTZ 2\nsource \"analytic test\"\n"
       <<"composition_proxy \"none\"\nbasis baryon_mass\nmetal_inventory gs98\ncomposition";
      auto c=composition((1-zs[iz])*us[iu],(1-zs[iz])*(1-us[iu])*vs[iv],zs[iz]);
      c.X[2]=(1-zs[iz])*(1-us[iu])*(1-vs[iv]);
      for(std::size_t k=0;k<TABLE_NSPEC;++k)f<<' '<<c.X[k];
      f<<"\nlog_t 4 4 5 6 7\n";
      f<<(gap?"log_q 7 -6 -4 -2 0 2 4 6\n":"log_q 4 -6 -2 2 6\n")<<"data\n";
      const double a=coefficient(us[iu],vs[iv],zs[iz],cubic);
      const std::vector<double> qs=gap?std::vector<double>{-6,-4,-2,0,2,4,6}:std::vector<double>{-6,-2,2,6};
      for(int it=0;it<4;++it)for(double lq:qs) {
        const bool valid=!(masked && iz>=first_masked) && !(gap && it==1 && lq==0) && !(isotope_mask && iv>0);
        f<<(valid?1:0)<<' '<<a*lq*std::log(10.)<<' '<<a<<" 0 0 0 0 0 0 0\n";
      }
    }
  for(int n:{4,5,6}) {
    std::ofstream f(dir/("family"+std::to_string(n)+".dat"));
    f<<std::setprecision(17)<<"EMBER_VARIABLE_METAL_HELMHOLTZ "<<(n==4?1:2)<<"\nmetals "<<n;
    for(int i=0;i<n;++i)f<<' '<<zs[i];
    f<<"\nhydrogen_share 4 0 0.25 0.7 1\nhelium3_share 3 0 0.2 1\n";
    for(int iz=0;iz<n;++iz)for(int iu=0;iu<4;++iu)for(int iv=0;iv<3;++iv)
      f<<'"'<<iz<<'-'<<iu<<'-'<<iv<<".dat\"\n";
  }
}
double response_difference(const VariableMetalHelmholtzEos& a,const VariableMetalHelmholtzEos& b,
                           double T,double rho,const Composition& c) {
  const auto ex=a.eval_with_derivatives(T,rho,c),ey=b.eval_with_derivatives(T,rho,c);
  const auto& x=ex.state;const auto& y=ey.state;
  const auto p=a.composition_potential(T,rho,c),q=b.composition_potential(T,rho,c);
  const auto h=a.composition_heat(T,rho,c),j=b.composition_heat(T,rho,c);
  double error=0;
  auto add=[&](double r,double s){error=std::max(error,std::abs(r-s)/std::max(1.,std::abs(r)));};
  add(x.P,y.P);add(x.E,y.E);add(x.S,y.S);add(x.cp,y.cp);add(x.grad_ad,y.grad_ad);
  add(x.cv,y.cv);add(x.chiT,y.chiT);add(x.chiRho,y.chiRho);add(x.delta,y.delta);add(x.Gamma1,y.Gamma1);
  add(ex.dE_dlnRho,ey.dE_dlnRho);add(ex.dcp_dlnT,ey.dcp_dlnT);add(ex.dcp_dlnRho,ey.dcp_dlnRho);
  add(ex.ddelta_dlnT,ey.ddelta_dlnT);add(ex.ddelta_dlnRho,ey.ddelta_dlnRho);
  add(ex.dgrad_ad_dlnT,ey.dgrad_ad_dlnT);add(ex.dgrad_ad_dlnRho,ey.dgrad_ad_dlnRho);
  add(p.phi,q.phi);
  for(std::size_t k=0;k<3;++k) {
    add(p.gradient[k],q.gradient[k]);add(h.exchange_enthalpy[k],j.exchange_enthalpy[k]);
    for(std::size_t l=0;l<3;++l)add(p.hessian[k][l],q.hessian[k][l]);
    for(std::size_t l=0;l<5;++l)add(h.enthalpy_partials[k][l],j.enthalpy_partials[k][l]);
  }
  return error;
}
}
int main() {
  const auto dir=std::filesystem::temp_directory_path()/
    ("ember-metal-extension-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  try {
    fixture(dir/"cubic",true,false);fixture(dir/"smooth",false,false);fixture(dir/"masked",false,true);
    using M=HelmholtzTableEos::Mixture;
    VariableMetalHelmholtzEos cubic(dir/"cubic/family6.dat",M::allow_documented_proxy);
    VariableMetalHelmholtzEos old(dir/"smooth/family4.dat",M::allow_documented_proxy);
    VariableMetalHelmholtzEos one(dir/"smooth/family5.dat",M::allow_documented_proxy);
    VariableMetalHelmholtzEos two(dir/"smooth/family6.dat",M::allow_documented_proxy);
    VariableMetalHelmholtzEos masked(dir/"masked/family6.dat",M::allow_documented_proxy);
    VariableMetalHelmholtzEos::pack_binary(dir/"smooth/family6.dat",dir/"smooth.bin");
    VariableMetalHelmholtzEos::pack_binary(dir/"smooth/family4.dat",dir/"old.bin");
    VariableMetalHelmholtzEos::pack_binary(dir/"masked/family6.dat",dir/"masked.bin");
    VariableMetalHelmholtzEos cached(dir/"smooth.bin",M::allow_documented_proxy);
    VariableMetalHelmholtzEos cached_old(dir/"old.bin",M::allow_documented_proxy);
    VariableMetalHelmholtzEos cached_masked(dir/"masked.bin",M::allow_documented_proxy);
    fixture(dir/"disconnected",true,false,4,true);
    VariableMetalHelmholtzEos disconnected(dir/"disconnected/family6.dat",M::allow_documented_proxy);
    HelmholtzTableEos fixed(dir/"disconnected/2-2-1.dat",M::allow_documented_proxy);
    auto check_intervals=[&](const Eos& eos,const Composition& c) {
      const double T=3e5,scale=std::pow(T/1e6,1.5);
      const double dense=1e3*scale,dilute=1e-3*scale,masked=scale;
      const double high_P=eos.eval(T,dense,c).P,low_P=eos.eval(T,dilute,c).P;
      check(std::abs(eos.rho_from_PT(T,high_P,c,dense*1.1)/dense-1)<1e-10,
            "PT inversion uses valid dense interval beyond a mask");
      check(std::abs(eos.rho_from_PT(T,low_P,c)/dilute-1)<1e-10,
            "PT inversion without a guess retains the dilute interval");
      check(throws([&]{eos.rho_from_PT(T,high_P,c,dilute);}) &&
            throws([&]{eos.rho_from_PT(T,low_P,c,dense);}),
            "PT inversion cannot cross a masked gap in either direction");
      check(throws([&]{eos.eval(T,masked,c);}) &&
            throws([&]{eos.rho_from_PT(T,high_P,c,masked);}),
            "direct queries and inversion guesses inside the mask are rejected");
    };
    check_intervals(fixed,fixed.composition());
    const auto gap_comp=composition(.5,.02,.025);
    check_intervals(disconnected,gap_comp);
    disconnected.validate_composition_domain(3e5,200,gap_comp);
    check(throws([&]{disconnected.validate_composition_domain(3e5,.2,gap_comp);}),
          "composition derivatives retain local masks");
    const double T=3e5,rho=.3;
    // Constant-pressure composition derivatives include the density response.
    // Test them by perturbing abundances and independently reinverting P.
    double isobaric_error=0,isobaric_density_error=0;
    for(auto c:{composition(.7,.02,.02),composition(.999,.0008,1e-5)}) {
      const double P=two.eval(T,rho,c).P;
      const auto response=two.isobaric_composition_response(T,rho,c);
      for(std::size_t j=0;j<3;++j) {
        const double x=j<2?c.X[j]:c.Z(),step=1e-4*std::min(x,c.X[2]);
        auto plus=c,minus=c;
        if(j<2){plus.X[j]+=step;minus.X[j]-=step;}
        else for(std::size_t k=METAL_BEGIN;k<METAL_END;++k){plus.X[k]*=1+step/x;minus.X[k]*=1-step/x;}
        plus.X[2]-=step;minus.X[2]+=step;
        const double rp=two.rho_from_PT(T,P,plus,rho),rm=two.rho_from_PT(T,P,minus,rho);
        const auto a=two.composition_potential(T,rp,plus),b=two.composition_potential(T,rm,minus);
        isobaric_density_error=std::max(isobaric_density_error,
            std::abs(std::log(rp/rm)/(2*step)-response.dlnRho[j])/(1+std::abs(response.dlnRho[j])));
        for(std::size_t k=0;k<3;++k) {
          const double scale=std::sqrt(std::abs(response.potential_hessian[j][j]*response.potential_hessian[k][k]));
          isobaric_error=std::max(isobaric_error,
              std::abs((a.gradient[k]-b.gradient[k])/(2*step)-response.potential_hessian[k][j])/scale);
          const double symmetry=std::abs(response.potential_hessian[k][j]-response.potential_hessian[j][k])/scale;
          check(symmetry<5e-15,"isobaric chemical matrix is symmetric to roundoff",symmetry);
        }
      }
      const auto partial=two.isobaric_composition_response(T,rho,c,{true,true,false});
      check(std::isnan(partial.dlnRho[2]) && std::isnan(partial.potential_hessian[2][2]),
            "unrequested isobaric composition channels remain undefined");
    }
    check(isobaric_error<2e-5,"isobaric chemical response vs fixed-pressure differences",isobaric_error);
    check(isobaric_density_error<2e-5,"isobaric density response vs pressure inversions",isobaric_density_error);
    double exact=0,preserved=0,extended_preserved=0,cache_error=0;
    bool thermal_channels_identical=true,unrequested_channels_nan=true;
    for(double z:{1e-6,.004,.015,.02,std::nextafter(.02,1.),.03,.04,.040001,.07,.12,.16,.18,.24,.3})
      for(double u:{.53,.73})for(double v:{.07,.15}) {
        const auto c=composition((1-z)*u,(1-z)*(1-u)*v,z);
        const auto s=cubic.eval(T,rho,c);const double a=coefficient(u,v,z,true);
        const double pr=constants::a_rad*std::pow(T,4)/3;
        exact=std::max({exact,std::abs(s.P/(rho*T*a+pr)-1),std::abs(s.E/(1.5*T*a+3*pr/rho)-1)});
        if(z<=.04) {
          preserved=std::max(preserved,response_difference(old,two,T,rho,c));
          preserved=std::max(preserved,response_difference(old,masked,T,rho,c));
          cache_error=std::max({cache_error,response_difference(old,cached_old,T,rho,c),
                               response_difference(masked,cached_masked,T,rho,c)});
        }
        cache_error=std::max(cache_error,response_difference(two,cached,T,rho,c));
        if(z<=.16)extended_preserved=std::max(extended_preserved,response_difference(one,two,T,rho,c));
        const auto full_p=two.composition_potential(T,rho,c);
        const auto thermal_p=two.composition_potential(T,rho,c,{true,true,true},false);
        const auto full_h=two.composition_heat(T,rho,c);
        const auto thermal_h=two.composition_heat(T,rho,c,{true,true,true},true,false);
        thermal_channels_identical &= full_p.phi==thermal_p.phi
          && full_p.gradient==thermal_p.gradient && full_p.dgradient_dlnT==thermal_p.dgradient_dlnT
          && full_p.dgradient_dlnRho==thermal_p.dgradient_dlnRho
          && full_h.material_delta==thermal_h.material_delta
          && full_h.exchange_enthalpy==thermal_h.exchange_enthalpy
          && full_h.radiation_enthalpy==thermal_h.radiation_enthalpy;
        for(std::size_t k=0;k<3;++k)for(std::size_t l=0;l<2;++l)
          thermal_channels_identical &= full_h.enthalpy_partials[k][l]==thermal_h.enthalpy_partials[k][l]
            && full_h.radiation_enthalpy_partials[k][l]==thermal_h.radiation_enthalpy_partials[k][l]
            && full_h.delta_partials[l]==thermal_h.delta_partials[l];
        for(std::size_t k=0;k<3;++k)for(std::size_t l=0;l<3;++l)
          unrequested_channels_nan &= std::isnan(thermal_p.hessian[k][l])
            && std::isnan(thermal_h.enthalpy_partials[k][2+l])
            && std::isnan(thermal_h.radiation_enthalpy_partials[k][2+l])
            && std::isnan(thermal_h.delta_partials[2+l]);
      }
    check(exact<2e-11,"arbitrary cubic source pressure/energy reproduced across both extensions",exact);
    check(preserved==0,"all low-Z responses unchanged, including ULP perturbation and masked distant planes",preserved);
    check(extended_preserved==0,"a further source plane preserves every previously covered response",extended_preserved);
    check(cache_error==0,"binary families preserve thermal and composition responses exactly",cache_error);
    check(thermal_channels_identical,"omitting unused composition Hessians leaves all requested channels identical");
    check(unrequested_channels_nan,"unrequested composition derivatives remain explicitly unavailable");
    {
      const auto c=composition(.3,.03,.1);
      std::optional<VariableMetalHelmholtzEos> replacement;
      replacement.emplace(dir/"smooth.bin",M::allow_documented_proxy);
      const void* address=&*replacement;
      const auto before=replacement->eval(T,rho,c);
      // Interleave derivative requests, then revisit the same state. A value
      // query must not supply zero-filled unrequested derivatives to a later
      // composition-force or heat query.
      const auto potential=replacement->composition_potential(T,rho,c);
      const auto heat=replacement->composition_heat(T,rho,c);
      replacement->composition_potential(T,rho,c,{true,true,true},false);
      const auto repeated=replacement->composition_potential(T,rho,c);
      const auto repeated_heat=replacement->composition_heat(T,rho,c);
      check(potential.gradient==repeated.gradient && potential.hessian==repeated.hessian
          && heat.enthalpy_partials==repeated_heat.enthalpy_partials,
            "repeated state retains the requested force and heat derivatives");
      check(throws([&]{replacement->eval(0,rho,c);})
          && throws([&]{replacement->eval(T,0,c);}),
            "a supported cached state does not admit invalid temperature or density");
      auto wrong_basis=c;wrong_basis.basis=static_cast<AbundanceBasis>(255);
      check(throws([&]{replacement->eval(T,rho,wrong_basis);}),
            "cached state still requires the correct abundance basis");
      replacement.reset();
      replacement.emplace(dir/"masked.bin",M::allow_documented_proxy);
      check(address==&*replacement,"replacement EOS occupies the same address");
      check(throws([&]{replacement->eval(T,rho,c);}),
            "replacement EOS retains its own source masks after a cached query");
      replacement.reset();
      replacement.emplace(dir/"cubic/family6.dat",M::allow_documented_proxy);
      const auto after=replacement->eval(T,rho,c),expected=cubic.eval(T,rho,c);
      check(after.P==expected.P && after.E==expected.E && after.P!=before.P,
            "replacement EOS uses the new material at the same composition");
    }
    check(!throws([&]{cached.validate_composition_domain(T,rho,composition(.3,.03,.1));}),
          "response reuse allows a supported composition state");
    check(throws([&]{cached_masked.validate_composition_domain(T,rho,composition(.3,.03,.1));}),
          "response reuse rejects masked composition derivative planes");
    check(throws([&]{cached.validate_composition_domain(T,rho,composition(.3,.03,.301));})
        && throws([&]{cached.validate_composition_domain(1.,rho,composition(.3,.03,.1));}),
          "response reuse retains composition and temperature source limits");
    check(throws([&]{cached_masked.eval(T,rho,composition(.3,.03,.1));}),"binary family preserves source masks");
    check(throws([&]{cached.eval(T,rho,composition(.3,.03,.301));}),"binary family still rejects extrapolation");
    check(throws([&]{VariableMetalHelmholtzEos::pack_binary(dir/"smooth/family6.dat",dir/"smooth.bin");}),
          "packing refuses to overwrite an existing input");
    std::filesystem::copy_file(dir/"smooth.bin",dir/"truncated.bin");
    std::filesystem::resize_file(dir/"truncated.bin",std::filesystem::file_size(dir/"truncated.bin")-1);
    check(throws([&]{VariableMetalHelmholtzEos bad(dir/"truncated.bin",M::allow_documented_proxy);}),
          "truncated binary input is rejected");
    std::filesystem::copy_file(dir/"smooth.bin",dir/"corrupt.bin");
    {
      std::fstream file(dir/"corrupt.bin",std::ios::in|std::ios::out|std::ios::binary);
      file.seekp(-80,std::ios::end);auto value=std::bit_cast<std::uint64_t>(2.);
      if constexpr(std::endian::native!=std::endian::little)value=std::byteswap(value);
      file.write(reinterpret_cast<const char*>(&value),8);
    }
    check(throws([&]{VariableMetalHelmholtzEos bad(dir/"corrupt.bin",M::allow_documented_proxy);}),
          "invalid binary mask is rejected");
    check(throws([&]{masked.eval(T,rho,composition(.3,.03,.1));}),"needed masked high-Z source is still rejected");
    check(throws([&]{two.eval(T,rho,composition(.3,.03,.301));}),"metal extrapolation remains rejected");
    double continuity=0,derivative=0,firstlaw=0;
    for(double z:{.04,.16}) {
      const auto a=two.composition_potential(T,rho,composition(.3,.03,z-1e-10));
      const auto b=two.composition_potential(T,rho,composition(.3,.03,z+1e-10));
      for(std::size_t k=0;k<3;++k) {
        continuity=std::max(continuity,std::abs(a.gradient[k]-b.gradient[k])/constants::R_gas);
        for(std::size_t l=0;l<3;++l)
          continuity=std::max(continuity,std::abs(a.hessian[k][l]-b.hessian[k][l])/constants::R_gas);
      }
    }
    check(continuity<2e-6,"potential gradient and Hessian continuous at both new joins",continuity);
    for(double z:{.039,.041,.1,.159,.161,.23}) {
      const auto c=composition(.3,.03,z);const auto s=two.eval(T,rho,c);
      const auto p=two.composition_potential(T,rho,c);const auto heat=two.composition_heat(T,rho,c);
      const double step=2e-6;
      for(std::size_t k=0;k<3;++k) {
        std::array<double,3> coords{.3,.03,z};coords[k]+=step;
        const auto plus=composition(coords[0],coords[1],coords[2]);coords[k]-=2*step;
        const auto minus=composition(coords[0],coords[1],coords[2]);
        const auto a=two.composition_potential(T,rho,plus),b=two.composition_potential(T,rho,minus);
        derivative=std::max(derivative,std::abs((a.phi-b.phi)/(2*step)-p.gradient[k])/constants::R_gas);
        for(std::size_t l=0;l<3;++l)
          derivative=std::max(derivative,std::abs((a.gradient[l]-b.gradient[l])/(2*step)-p.hessian[l][k])/constants::R_gas);
        const auto ha=two.composition_heat(T,rho,plus),hb=two.composition_heat(T,rho,minus);
        for(std::size_t l=0;l<3;++l)
          derivative=std::max(derivative,std::abs((ha.exchange_enthalpy[l]-hb.exchange_enthalpy[l])/(2*step)
                                                -heat.enthalpy_partials[l][2+k])/(T*constants::R_gas));
      }
      const auto a=two.eval(T,rho*std::exp(step),c),b=two.eval(T,rho*std::exp(-step),c);
      firstlaw=std::max(firstlaw,std::abs((a.E-b.E)/(2*step)-s.P/rho*(1-s.chiT))/(T*s.cv));
    }
    check(derivative<5e-6,"composition forces, Hessian and material-heat derivatives match finite differences",derivative);
    check(firstlaw<2e-7,"enriched states retain thermodynamic first-law identity",firstlaw);
    {
      using L=VariableMetalHelmholtzEos::LowMetalInterpolation;
      fixture(dir/"trace_masked",false,true,3);
      for(auto mode:{L::quadratic,L::quadratic_local}) {
        const double join_lo=mode==L::quadratic?.005:.02,join_hi=mode==L::quadratic?.02:.04;
        VariableMetalHelmholtzEos local(dir/"smooth/family6.dat",M::allow_documented_proxy,mode);
        VariableMetalHelmholtzEos trace_masked(dir/"trace_masked/family6.dat",M::allow_documented_proxy,mode);
        VariableMetalHelmholtzEos original_masked(dir/"trace_masked/family6.dat",M::allow_documented_proxy);
        const auto trace=composition(.993,.003,1e-30);
        check(!throws([&]{trace_masked.eval(T,rho,trace);trace_masked.composition_potential(T,rho,trace);
              trace_masked.composition_heat(T,rho,trace);trace_masked.validate_composition_domain(T,rho,trace);}),
              "trace-metal values, forces, heat and reuse need only the three low-metal planes");
        check(throws([&]{original_masked.eval(T,rho,trace);}),
              "default cubic retains the original source requirements");
        check(!throws([&]{const auto c=composition(.3,.03,join_lo);
              trace_masked.eval(T,rho,c);trace_masked.composition_potential(T,rho,c);
              trace_masked.composition_heat(T,rho,c);trace_masked.validate_composition_domain(T,rho,c);}),
              "quadratic endpoint needs no fourth plane, including composition derivatives");
        check(throws([&]{trace_masked.eval(T,rho,composition(.3,.03,.5*(join_lo+join_hi)));}),
              "blended interval still requires its fourth source plane");
        double joins=0,coarse_joins=0,fd=0,preserved_high=0;
        for(double z:{join_lo,join_hi}) {
          for(double offset:{1e-9,1e-11}) {
            auto& error=offset>1e-10?coarse_joins:joins;
            const auto a=local.composition_potential(T,rho,composition(.3,.03,z-offset));
            const auto b=local.composition_potential(T,rho,composition(.3,.03,z+offset));
            for(std::size_t k=0;k<3;++k) {
              error=std::max(error,std::abs(a.gradient[k]-b.gradient[k])/constants::R_gas);
              for(std::size_t l=0;l<3;++l)
                error=std::max(error,std::abs(a.hessian[k][l]-b.hessian[k][l])/constants::R_gas);
            }
          }
        }
        // At a C2 join the third derivative can jump. A centered difference
        // crossing it has an O(h), rather than O(h^2), Hessian error. Check
        // derivatives on both sides here and the limiting values separately.
        for(double z:{.001,.004,.0049,.0051,.0075,.013,.0199,.0201,.025,.035,.0399,.0401,.06}) {
          const auto c=composition(.3,.03,z);
          const auto p=local.composition_potential(T,rho,c);
          const auto h=local.composition_heat(T,rho,c);
          const double step=5e-7;
          for(std::size_t k=0;k<3;++k) {
            std::array<double,3> x{.3,.03,z};x[k]+=step;const auto plus=composition(x[0],x[1],x[2]);
            x[k]-=2*step;const auto minus=composition(x[0],x[1],x[2]);
            const auto a=local.composition_potential(T,rho,plus),b=local.composition_potential(T,rho,minus);
            const auto ha=local.composition_heat(T,rho,plus),hb=local.composition_heat(T,rho,minus);
            fd=std::max(fd,std::abs((a.phi-b.phi)/(2*step)-p.gradient[k])/constants::R_gas);
            for(std::size_t l=0;l<3;++l) {
              fd=std::max(fd,std::abs((a.gradient[l]-b.gradient[l])/(2*step)-p.hessian[l][k])/constants::R_gas);
              fd=std::max(fd,std::abs((ha.exchange_enthalpy[l]-hb.exchange_enthalpy[l])/(2*step)
                                       -h.enthalpy_partials[l][2+k])/(T*constants::R_gas));
            }
          }
          if(c.Z()>=join_hi)preserved_high=std::max(preserved_high,response_difference(two,local,T,rho,c));
        }
        check(joins<2e-6,"low-metal joins preserve continuous force and curvature",joins);
        check(joins<.03*coarse_joins,"join differences shrink with the distance to the endpoint",joins/coarse_joins);
        check(fd<5e-6,"low-metal forces, curvature and heat differentiate the same potential",fd);
        check(preserved_high==0,"source interpolation above the selected metal join is unchanged",preserved_high);
        const auto a=local.composition_potential(T,rho,composition(.993,.003,1e-30));
        const auto b=local.composition_potential(T,rho,composition(.993,.003,1e-29));
        double ions=0;for(const auto& m:gs98_metals)if(m.charge!=19)ions+=m.fraction/m.mass_number;
        check(std::abs((b.gradient[2]-a.gradient[2])/(constants::R_gas*ions*std::log(10.))-1)<1e-10,
              "trace metal chemical potential retains exact logarithmic ideal mixing");
      }
    }
    {
      using I=VariableMetalHelmholtzEos::IsotopeInterpolation;
      using L=VariableMetalHelmholtzEos::LowMetalInterpolation;
      VariableMetalHelmholtzEos mapped(dir/"smooth/family6.dat",M::allow_documented_proxy,L::cubic,{},false,{},I::number_density);
      VariableMetalHelmholtzEos mapped_gap(dir/"disconnected/family6.dat",M::allow_documented_proxy,L::cubic,{},false,{},I::number_density);
      check_intervals(mapped_gap,gap_comp);
      double state_error=0,derivative_error=0,range_error=0;
      auto relative=[&](double a,double b){state_error=std::max(state_error,std::abs(a-b)/(1+std::abs(b)));};
      const double tt=2.413e5,rr=123.4;
      for(const auto xyz:std::array<std::array<double,3>,3>{{{.2,.05,.02},{.7,.02,.001},{.93,.01,.004}}}) {
        const auto c=composition(xyz[0],xyz[1],xyz[2]);const double f=1+c.X[1]/3;
        const auto transformed=composition(c.X[0]/f,0,c.Z()/f);
        const auto a=mapped.eval(tt,rr,c),b=two.eval(tt,rr*f,transformed);
        const double n3=c.X[1]/3,n4=c.X[2]/4;
        const double isotope=constants::R_gas*(n3*std::log(n3)+n4*std::log(n4)
            -(n3+n4)*std::log(n3+n4)-1.5*n3*std::log(nuclides[1].A/nuclides[2].A));
        relative(a.P,b.P);relative(a.E,f*b.E);relative(a.S,f*b.S-isotope);
        relative(a.cp,f*b.cp);relative(a.cv,f*b.cv);relative(a.grad_ad,b.grad_ad);
        relative(mapped.rho_from_PT(tt,a.P,c,rr*1.01),rr);
        mapped.validate_composition_domain(tt,rr,c);
        const auto ra=*mapped.density_range_near(tt,c,rr),rb=*two.density_range_near(tt,transformed,rr*f);
        range_error=std::max({range_error,std::abs(ra.min*f/rb.min-1),std::abs(ra.max*f/rb.max-1)});
        const auto p=mapped.composition_potential(tt,rr,c);const auto heat=mapped.composition_heat(tt,rr,c);
        const double step=1e-6;
        for(std::size_t k=0;k<3;++k) {
          auto x=xyz;x[k]+=step;const auto plus=composition(x[0],x[1],x[2]);
          x[k]-=2*step;const auto minus=composition(x[0],x[1],x[2]);
          const auto pp=mapped.composition_potential(tt,rr,plus),pm=mapped.composition_potential(tt,rr,minus);
          const auto hp=mapped.composition_heat(tt,rr,plus),hm=mapped.composition_heat(tt,rr,minus);
          derivative_error=std::max(derivative_error,std::abs((pp.phi-pm.phi)/(2*step)-p.gradient[k])/constants::R_gas);
          for(std::size_t l=0;l<3;++l) {
            derivative_error=std::max(derivative_error,std::abs((pp.gradient[l]-pm.gradient[l])/(2*step)-p.hessian[l][k])/(constants::R_gas+std::abs(p.hessian[l][k])));
            derivative_error=std::max(derivative_error,std::abs((hp.exchange_enthalpy[l]-hm.exchange_enthalpy[l])/(2*step)-heat.enthalpy_partials[l][2+k])/(tt*constants::R_gas));
          }
        }
      }
      check(state_error<1e-10,"isotope mapping preserves source state and restores physical isotope entropy",state_error);
      VariableMetalHelmholtzEos::pack_binary(dir/"smooth/family6.dat",dir/"isotope-text.bin",true);
      VariableMetalHelmholtzEos::pack_binary(dir/"smooth.bin",dir/"isotope-binary.bin",true);
      VariableMetalHelmholtzEos single_text(dir/"isotope-text.bin",M::allow_documented_proxy,L::cubic,{},false,{},I::number_density);
      VariableMetalHelmholtzEos single_binary(dir/"isotope-binary.bin",M::allow_documented_proxy,L::cubic,{},false,{},I::number_density);
      const auto single_comp=composition(.7,.04,.001);
      check(response_difference(mapped,single_text,tt,rr,single_comp)==0 &&
            response_difference(mapped,single_binary,tt,rr,single_comp)==0,
            "removing unused isotope planes preserves all values, forces and heat derivatives");
      check(throws([&]{VariableMetalHelmholtzEos invalid(dir/"isotope-binary.bin",M::allow_documented_proxy);}),
            "one-plane source requires explicit number-density isotope selection");
      check(range_error<1e-13,"mapped density support uses the physical density coordinate",range_error);
      check(derivative_error<5e-6,"mapped forces, curvature and transported heat match finite differences",derivative_error);
      fixture(dir/"isotope_masked",false,false,4,false,true);
      VariableMetalHelmholtzEos isotope_masked(dir/"isotope_masked/family6.dat",M::allow_documented_proxy,L::cubic,{},false,{},I::number_density);
      VariableMetalHelmholtzEos original_isotope_masked(dir/"isotope_masked/family6.dat",M::allow_documented_proxy);
      const auto c=composition(.7,.04,.001);
      check(!throws([&]{isotope_masked.eval(tt,rr,c);isotope_masked.composition_potential(tt,rr,c);
          isotope_masked.composition_heat(tt,rr,c);isotope_masked.validate_composition_domain(tt,rr,c);}),
          "mapped values, forces, heat and support need only zero-He3 planes");
      check(throws([&]{original_isotope_masked.eval(tt,rr,c);}),"tabulated isotope mode still requires its nonzero-He3 planes");
      VariableMetalHelmholtzEos mapped_quantum(dir/"smooth/family6.dat",M::allow_documented_proxy,L::cubic,{},true,{},I::number_density);
      const auto q=ion_quantum_liquid_jets(1e6,rr,c,1)[0];
      const auto base=mapped.eval(1e6,rr,c),quantum=mapped_quantum.eval(1e6,rr,c);
      check(std::abs((quantum.P-base.P)-rr*1e6*q[0][1])/base.P<1e-12 &&
            std::abs((quantum.E-base.E)+1e6*q[1][0])/std::abs(base.E)<1e-12,
            "quantum correction uses original physical abundances and density exactly once");
    }
  }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());++failures;}
  std::filesystem::remove_all(dir);
  return failures?1:0;
}

#include "ember/metal_group_transport.hpp"
#include "ember/eos_variable_metal.hpp"
#include "ember/eos_component.hpp"
#include "ember/constants.hpp"
#include "ember/gs98_mixture.hpp"
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace ember {
namespace {
[[noreturn]] void fail(const std::string& m){throw std::domain_error("metal group face: "+m);}
// The fixed GS98 metal pattern as one group, in the kernel's conventions (the reference for the electron-density ratio).
const MetalGroupDefinition& pattern_definition(){
  static const MetalGroupDefinition d=[]{MetalGroupDefinition p;std::vector<MetalGroupSpecies> g;
    for(const auto& m:gs98_metals)g.push_back({m.mass_number,m.charge,m.fraction});p.groups.push_back(g);return p;}();
  return d;}
}
MetalGroupFaces::MetalGroupFaces(const VariableMetalHelmholtzEos& eos,const ScreenedCollisionTransport& c,MetalGroupFaceOptions o)
    :eos_(eos),collisions_(c),o_(std::move(o)) {
  if(o_.inert.empty()||o_.inert.size()>GROUP_MAX_INERT)throw std::invalid_argument("metal group face: one to six inert groups required");
  if(!(o_.finite_difference>0&&o_.finite_difference<1e-2))throw std::invalid_argument("metal group face: invalid finite-difference step");
}
GroupVector MetalGroupFaces::rates(double mlo,double mhi,const Point& lo,const Composition& a,const GroupVector& va,
    const Point& hi,const Composition& b,const GroupVector& vb,double* dissipation,GroupVector* by_species,GroupVector* forces) const {
  const std::size_t G=o_.inert.size(),groups=3+G;
  check_group_state(a,va,G);check_group_state(b,vb,G);
  if(va[GROUP_D]!=0||vb[GROUP_D]!=0)fail("initial-D transport requires an isotope-aware provider");
  if(!(mhi>mlo))fail("invalid mass interval");
  // Kernel groups: C12, C13, N14, then the inert groups (fixed internal species).
  MetalGroupDefinition def;def.groups={{{12,6,1}},{{13,6,1}},{{14,7,1}}};
  for(const auto& g:o_.inert)def.groups.push_back(g);
  if(o_.first_trace_inert<G)def.first_trace=3+o_.first_trace_inert;
  def.direct_log10_strength=o_.direct_log10_strength;def.direct_log_moments=o_.direct_log_moments;
  auto fractions=[&](const GroupVector& v){std::vector<double> z;for(std::size_t k=0;k<groups;++k)z.push_back(v[2+k]);
    for(double x:z)if(!(x>0))fail("independent groups require positive group fractions");return z;};
  struct End{double T,rho,r;std::array<double,2> light{};std::vector<double> group;};
  const std::array<bool,3> active{a.X[0]>0&&b.X[0]>0,a.X[1]>0&&b.X[1]>0,true};
  if((a.X[0]>0)!=(b.X[0]>0)||(a.X[1]>0)!=(b.X[1]>0))fail("H/He3 presence differs across the face");
  auto endpoint=[&](const Point& p,const Composition& c,const GroupVector& v){
    End e{std::exp(p.lnT),std::exp(p.lnrho),std::exp(p.lnr)};
    if(e.T<o_.minimum_temperature)fail("temperature below the declared transport domain");
    const auto pot=eos_.composition_potential(e.T,e.rho,c,active,false);
    MetalGroupCorrection d;
    if(o_.potential_correction){metal_group_correction_domain(e.T,e.rho,c,o_.correction_domain);
      d=metal_group_free_energy_correction(e.T,e.rho,{c.X[0],c.X[1],fractions(v)},def,o_.potential);}
    for(std::size_t k=0;k<2;++k)if(active[k])e.light[k]=pot.gradient[k]+(o_.potential_correction?d.gradient[k][0][0]:0.);
    for(std::size_t g=0;g<groups;++g)e.group.push_back(pot.gradient[2]+(o_.potential_correction?d.gradient[2+g][0][0]:0.));
    return e;};
  const End L=endpoint(lo,a,va),R=endpoint(hi,b,vb);
  // Face mean state, as in the production face.
  const double Tb=std::exp(.5*(lo.lnT+hi.lnT)),rhob=.5*(L.rho+R.rho),rb=.5*(L.r+R.r);
  const auto cm=mean_composition(a,b);GroupVector vm{};for(std::size_t k=0;k<GROUP_N;++k)vm[k]=.5*(va[k]+vb[k]);
  const double xb=cm.X[0],yb=cm.X[1];const auto zm=fractions(vm);
  double length;
  if(o_.group_screening){
    // Actual n_e in the EOS convention: lookup value times the group/pattern ratio (kernel convention, exact at the pattern).
    const double ratio=ScreenedCollisionTransport::group_electron_density(rhob,xb,yb,zm,def)/
        ScreenedCollisionTransport::group_electron_density(rhob,xb,yb,{cm.Z()},pattern_definition());
    const double ne=cm.mu_elec_inv()*constants::NA*rhob*ratio;
    const auto electrons=ElectronGas().eval(Tb,rhob*ratio,cm);const double stiffness=electrons.dP_dlnRho/ne;
    if(!(stiffness>0))fail("invalid electron stiffness");
    length=ScreenedCollisionTransport::group_screening(Tb,rhob,xb,yb,zm,def,stiffness,true).length;
  } else {
    const double ne=cm.mu_elec_inv()*constants::NA*rhob;
    const auto electrons=ElectronGas().eval(Tb,rhob,cm);const double stiffness=electrons.dP_dlnRho/ne;
    if(!(stiffness>0))fail("invalid electron stiffness");
    length=ScreenedCollisionTransport::screening_length(Tb,rhob,xb,yb,cm.Z(),stiffness,true);
  }
  const auto kin=collisions_.metal_groups_eval(Tb,rhob,xb,yb,zm,length,def);
  // Exchange enthalpies from the same potential: T(delta d/dln rho - d/dln T) of each composition potential.
  const auto potm=eos_.composition_potential(Tb,rhob,cm,active,false);
  const auto f=eos_.material_jets(Tb,rhob,cm,1)[0];
  MetalGroupCorrection dm;HelmholtzJet df{};
  if(o_.potential_correction){metal_group_correction_domain(Tb,rhob,cm,o_.correction_domain);
    dm=metal_group_free_energy_correction(Tb,rhob,{xb,yb,zm},def,o_.potential);df=dm.value;}
  const double den=f[0][1]+df[0][1]+f[0][2]+df[0][2];if(!(den>0))fail("invalid material density response");
  const double delta=(f[0][1]+df[0][1]+f[1][1]+df[1][1])/den;
  auto enthalpy=[&](std::size_t channel,std::size_t variable){
    double g01=potm.dgradient_dlnRho[channel],g10=potm.dgradient_dlnT[channel];
    if(o_.potential_correction){g01+=dm.gradient[variable][0][1];g10+=dm.gradient[variable][1][0];}
    return Tb*(delta*g01-g10);};
  const std::size_t lt=kin.light,nc=lt+groups;
  std::vector<std::size_t> light_channel;for(std::size_t k=0;k<2;++k)if(active[k])light_channel.push_back(k);
  if(light_channel.size()!=lt)fail("light-species coordinates differ between EOS and kernel");
  std::vector<double> force(nc);const double dTT=(R.T-L.T)/(L.T*R.T);
  for(std::size_t c=0;c<lt;++c){const auto k=light_channel[c];
    force[c]=R.light[k]-L.light[k]+(enthalpy(k,k)+kin.transport_enthalpy[c])*dTT;}
  for(std::size_t g=0;g<groups;++g)
    force[lt+g]=R.group[g]-L.group[g]+(enthalpy(2,2+g)+kin.transport_enthalpy[lt+g])*dTT;
  const double area=4*M_PI*rb*rb,geometry=area*area*rhob/(mhi-mlo);
  GroupVector out{};double heat=0;
  for(std::size_t i=0;i<nc;++i){double r=0;for(std::size_t j=0;j<nc;++j)r-=geometry*kin.mobility[i][j]*force[j];
    heat-=Tb*r*force[i];
    const std::size_t si=i<lt?light_channel[i]:2+(i-lt);if(by_species)(*by_species)[si]=-Tb*r*force[i];
    if(forces)(*forces)[si]=force[i];
    out[si]=r;}
  if(dissipation)*dissipation=heat;
  return out;
}
GroupFaceResponse MetalGroupFaces::eval(double mlo,double mhi,const Point& lo,const Composition& a,const GroupVector& va,
    const Point& hi,const Composition& b,const GroupVector& vb,bool derivatives) const {
  if(o_.solid_response && o_.solid_mobility<1) {
    if(!(o_.solid_mobility>=0))fail("solid mobility fraction must lie in [0,1]");
    const double Tb=std::exp(.5*(lo.lnT+hi.lnT)),rhob=.5*(std::exp(lo.lnrho)+std::exp(hi.lnrho));
    const auto w=o_.solid_response(Tb,rhob,mean_composition(a,b));
    if(!(w[0]>=0 && w[0]<=1))fail("invalid solid fraction");
    const double factor=1-(1-o_.solid_mobility)*w[0];
    auto plain=o_;plain.solid_response=nullptr;
    auto out=MetalGroupFaces(eos_,collisions_,plain).eval(mlo,mhi,lo,a,va,hi,b,vb,derivatives);
    for(auto& r:out.rate)r*=factor;
    if(derivatives)for(std::size_t k=0;k<GROUP_N;++k)for(std::size_t j=0;j<GROUP_N;++j){out.dleft[k][j]*=factor;out.dright[k][j]*=factor;}
    return out;
  }
  if(derivatives && !o_.finite_difference_jacobian)return analytic(mlo,mhi,lo,a,va,hi,b,vb);
  GroupFaceResponse out;out.rate=rates(mlo,mhi,lo,a,va,hi,b,vb);
  if(!derivatives)return out;
  // Central-difference Jacobian with respect to each present independent mass at each endpoint.
  const std::size_t last=GROUP_INERT+o_.inert.size();
  for(int side=0;side<2;++side)for(std::size_t j=0;j<last;++j){
    const GroupVector& v=side?vb:va;if(!(v[j]>0))continue;
    const double h=o_.finite_difference*v[j];GroupVector p=v,m=v;p[j]+=h;m[j]-=h;
    const auto& c=side?b:a;const auto cp=group_composition(c,p),cmn=group_composition(c,m);
    const auto rp=side?rates(mlo,mhi,lo,a,va,hi,cp,p):rates(mlo,mhi,lo,cp,p,hi,b,vb);
    const auto rm=side?rates(mlo,mhi,lo,a,va,hi,cmn,m):rates(mlo,mhi,lo,cmn,m,hi,b,vb);
    for(std::size_t k=0;k<GROUP_N;++k)(side?out.dright:out.dleft)[k][j]=(rp[k]-rm[k])/(2*h);
  }
  return out;
}
// Analytic face Jacobian with respect to the independent masses of both endpoints (structure frozen), by the chain rule:
// rate_i = -geometry sum_j L_ij(mean) F_j,  F_j = phi_j(R) - phi_j(L) + H_j(mean) dTT.
// dphi/ds: EOS composition Hessian plus the group-correction Hessian (same potential as the forces). dL/ds and the kinetic
// enthalpy: Differential partials of the group kernel with respect to the face-mean fractions and the screening length,
// whose composition dependence enters through screening_derivatives and the electron stiffness. Exchange-enthalpy
// partials: production composition_heat partials plus the correction's thermal Hessian entries; the composition
// dependence of delta through the correction is omitted (Jacobian only; the residual is exact).
GroupFaceResponse MetalGroupFaces::analytic(double mlo,double mhi,const Point& lo,const Composition& a,const GroupVector& va,
    const Point& hi,const Composition& b,const GroupVector& vb) const {
  const std::size_t G=o_.inert.size(),groups=3+G,S=2+groups;   // state variables: X, Y3, C12, C13, N14, inert...
  check_group_state(a,va,G);check_group_state(b,vb,G);
  if(va[GROUP_D]!=0||vb[GROUP_D]!=0)fail("initial-D transport requires an isotope-aware provider");
  if(!(mhi>mlo))fail("invalid mass interval");
  MetalGroupDefinition def;def.groups={{{12,6,1}},{{13,6,1}},{{14,7,1}}};
  for(const auto& g:o_.inert)def.groups.push_back(g);
  if(o_.first_trace_inert<G)def.first_trace=3+o_.first_trace_inert;
  def.direct_log10_strength=o_.direct_log10_strength;def.direct_log_moments=o_.direct_log_moments;
  auto fractions=[&](const GroupVector& v){std::vector<double> z;for(std::size_t k=0;k<groups;++k)z.push_back(v[2+k]);
    for(double x:z)if(!(x>0))fail("independent groups require positive group fractions");return z;};
  const std::array<bool,3> active{a.X[0]>0&&b.X[0]>0,a.X[1]>0&&b.X[1]>0,true};
  if((a.X[0]>0)!=(b.X[0]>0)||(a.X[1]>0)!=(b.X[1]>0))fail("H/He3 presence differs across the face");
  // EOS channel of each state variable (X, Y3, Z for every metal group) and the correction variable index (same order).
  auto channel=[&](std::size_t s){return s<2?s:std::size_t(2);};
  struct End{double T,rho,r;std::vector<double> phi;std::vector<std::vector<double>> hess;};
  // coordinates: state variables that move (H, He3 when present, all groups); coord index == state index here.
  auto endpoint=[&](const Point& p,const Composition& c,const GroupVector& v){
    End e{std::exp(p.lnT),std::exp(p.lnrho),std::exp(p.lnr)};
    if(e.T<o_.minimum_temperature)fail("temperature below the declared transport domain");
    const auto pot=eos_.composition_potential(e.T,e.rho,c,active,true);
    MetalGroupCorrection d;
    if(o_.potential_correction){metal_group_correction_domain(e.T,e.rho,c,o_.correction_domain);
      d=metal_group_free_energy_correction(e.T,e.rho,{c.X[0],c.X[1],fractions(v)},def,o_.potential);}
    e.phi.assign(S,0.);e.hess.assign(S,std::vector<double>(S,0.));
    for(std::size_t i=0;i<S;++i){if(i<2&&!active[i])continue;
      e.phi[i]=pot.gradient[channel(i)]+(o_.potential_correction?d.gradient[i][0][0]:0.);
      for(std::size_t k=0;k<S;++k){if(k<2&&!active[k])continue;
        e.hess[i][k]=pot.hessian[channel(i)][channel(k)]+(o_.potential_correction?d.hessian[i][k][0][0]:0.);}}
    return e;};
  const End L=endpoint(lo,a,va),R=endpoint(hi,b,vb);
  const double Tb=std::exp(.5*(lo.lnT+hi.lnT)),rhob=.5*(L.rho+R.rho),rb=.5*(L.r+R.r);
  const auto cm=mean_composition(a,b);GroupVector vm{};for(std::size_t k=0;k<GROUP_N;++k)vm[k]=.5*(va[k]+vb[k]);
  const double xb=cm.X[0],yb=cm.X[1];const auto zm=fractions(vm);
  const double Ye=cm.mu_elec_inv();
  // d(length)/d(mean state variable): direct composition partials plus the stiffness response to n_e.
  std::vector<double> dlength(S,0.);double length;
  if(o_.group_screening){
    const auto pat=ScreenedCollisionTransport::group_screening(Tb,rhob,xb,yb,{cm.Z()},pattern_definition(),1.,true);
    const double ngrp=ScreenedCollisionTransport::group_electron_density(rhob,xb,yb,zm,def),ratio=ngrp/pat.electron_density;
    const double ne=Ye*constants::NA*rhob*ratio;
    const auto el=ElectronGas().eval_with_derivatives(Tb,rhob*ratio,cm);const double stiffness=el.dP_dlnRho/ne;
    if(!(stiffness>0))fail("invalid electron stiffness");
    const auto gs=ScreenedCollisionTransport::group_screening(Tb,rhob,xb,yb,zm,def,stiffness,true);length=gs.length;
    const double dlnstiff_dlnne=el.d2P_dlnRho2/el.dP_dlnRho-1;
    for(std::size_t s=0;s<S;++s){if(s<2&&!active[s])continue;
      const double dYe=s==0?.5:(s==1?1./6:gs98_ion_moment(1)-.5);   // lookup (pattern) electron fraction
      const double dlnne=dYe/Ye+gs.dne[s]/ngrp-pat.dne[s<2?s:2]/pat.electron_density;
      dlength[s]=length*(gs.partials[s]+gs.ln_stiffness*dlnstiff_dlnne*dlnne);}
  } else {
    const double ne=Ye*constants::NA*rhob;
    const auto el=ElectronGas().eval_with_derivatives(Tb,rhob,cm);const double stiffness=el.dP_dlnRho/ne;
    if(!(stiffness>0))fail("invalid electron stiffness");
    const auto sd=ScreenedCollisionTransport::screening_derivatives(Tb,rhob,xb,yb,cm.Z(),stiffness,true);length=sd.value;
    const double dlnstiff_dlnne=el.d2P_dlnRho2/el.dP_dlnRho-1;
    for(std::size_t s=0;s<S;++s){if(s<2&&!active[s])continue;
      const double dYe=s==0?.5:(s==1?1./6:gs98_ion_moment(1)-.5);
      dlength[s]=sd.partials[s<2?2+s:4]+sd.partials[5]*stiffness*dlnstiff_dlnne*dYe/Ye;}
  }
  const auto kd=collisions_.metal_groups_derivatives(Tb,rhob,xb,yb,zm,length,def);const auto& kin=kd.value;
  // kernel partial with respect to mean state variable s (including the screening-length path)
  const std::size_t lt=kin.light,nc=lt+groups,K=4+groups;   // kernel partial index of ln length
  std::vector<std::size_t> light_channel;for(std::size_t k=0;k<2;++k)if(active[k])light_channel.push_back(k);
  if(light_channel.size()!=lt)fail("light-species coordinates differ between EOS and kernel");
  auto coord_state=[&](std::size_t c){return c<lt?light_channel[c]:2+(c-lt);};
  auto kpartial=[&](std::size_t s){std::size_t idx=s<2?2+s:4+(s-2);return idx;};
  // Exchange enthalpies (value as in rates()) and their composition partials.
  const auto potm=eos_.composition_potential(Tb,rhob,cm,active,false);
  const auto f=eos_.material_jets(Tb,rhob,cm,1)[0];
  MetalGroupCorrection dm;HelmholtzJet df{};
  if(o_.potential_correction){metal_group_correction_domain(Tb,rhob,cm,o_.correction_domain);
    dm=metal_group_free_energy_correction(Tb,rhob,{xb,yb,zm},def,o_.potential);df=dm.value;}
  const double den=f[0][1]+df[0][1]+f[0][2]+df[0][2];if(!(den>0))fail("invalid material density response");
  const double delta=(f[0][1]+df[0][1]+f[1][1]+df[1][1])/den;
  const auto heat=eos_.composition_heat(Tb,rhob,cm,active,true,true);
  std::vector<double> H(nc);std::vector<std::vector<double>> dH(nc,std::vector<double>(S,0.));
  for(std::size_t c=0;c<nc;++c){const auto s=coord_state(c),ch=channel(s);
    double g01=potm.dgradient_dlnRho[ch],g10=potm.dgradient_dlnT[ch];
    if(o_.potential_correction){g01+=dm.gradient[s][0][1];g10+=dm.gradient[s][1][0];}
    H[c]=Tb*(delta*g01-g10)+kin.transport_enthalpy[c];
    for(std::size_t k=0;k<S;++k){if(k<2&&!active[k])continue;
      double v=heat.enthalpy_partials[ch][2+channel(k)];
      if(o_.potential_correction)v+=Tb*(delta*dm.hessian[s][k][0][1]-dm.hessian[s][k][1][0]);
      v+=kd.partials[kpartial(k)].transport_enthalpy[c]+kd.partials[K].transport_enthalpy[c]*dlength[k]/length;
      dH[c][k]=v;}}
  const double dTT=(R.T-L.T)/(L.T*R.T),area=4*M_PI*rb*rb,geometry=area*area*rhob/(mhi-mlo);
  std::vector<double> F(nc);
  for(std::size_t c=0;c<nc;++c){const auto s=coord_state(c);F[c]=R.phi[s]-L.phi[s]+H[c]*dTT;}
  GroupFaceResponse out;
  for(std::size_t i=0;i<nc;++i){
    const auto si=coord_state(i);double r=0;for(std::size_t j=0;j<nc;++j)r-=geometry*kin.mobility[i][j]*F[j];out.rate[si]=r;
    for(std::size_t k=0;k<S;++k){if(k<2&&!active[k])continue;
      double dLF=0,dl=0,dr=0;
      for(std::size_t j=0;j<nc;++j){
        const double dLij=kd.partials[kpartial(k)].mobility[i][j]+kd.partials[K].mobility[i][j]*dlength[k]/length;
        dLF+=dLij*F[j];const auto sj=coord_state(j);
        dl+=kin.mobility[i][j]*(-L.hess[sj][k]+.5*dH[j][k]*dTT);
        dr+=kin.mobility[i][j]*(R.hess[sj][k]+.5*dH[j][k]*dTT);}
      out.dleft[si][k]=-geometry*(.5*dLF+dl);out.dright[si][k]=-geometry*(.5*dLF+dr);}
  }
  return out;
}
} // namespace ember

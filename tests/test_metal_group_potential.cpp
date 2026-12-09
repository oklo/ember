// Thermodynamic checks of the metal-group free-energy correction.
#include "ember/metal_group_potential.hpp"
#include "ember/cold_helium_base.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/constants.hpp"
#include "ember/eos_component.hpp"
#include <cmath>
#include <cstdio>
#include <iostream>
using namespace ember;
int failures=0;
void check(bool ok,const char* what,double v){if(!ok){++failures;std::cerr<<"FAIL "<<what<<' '<<v<<'\n';}}
MetalGroupDefinition pattern_groups(double Z,std::vector<double>& Zg){
  MetalGroupSpec s;s.groups={{0},{1},{2},{3},{17},{}};for(std::size_t k=0;k<gs98_metals.size();++k)if(k>3&&k!=17)s.groups[5].push_back(k);
  s.trace_from=5;return metal_group_definition(s,Z,Zg);}
int main(){
  struct St{double T,rho,X,Y3,Z;};
  const St st[]={{2.03e5,5.06e4,2e-8,1e-14,.136},{2.0e5,1.97e4,4e-6,4e-9,1.2e-3},{5.0e5,3e4,1e-5,1e-8,.05},{8.0e5,2e4,1e-4,1e-7,.03},{3e6,500,1e-3,1e-5,.02}};
  double wPattern=0,wWeighted=0,wThermal=0,wGrad=0,wHess=0,wSym=0,wElec=0;
  for(const auto& s:st){
    std::vector<double> Zg;const auto def=pattern_groups(s.Z,Zg);const std::size_t G=Zg.size();
    // (3) common pattern: dF and all T/rho entries vanish; weighted group gradient vanishes.
    {MetalGroupState p{s.X,s.Y3,Zg};const auto d=metal_group_free_energy_correction(s.T,s.rho,p,def);
     const double scale=constants::R_gas*s.Z;   // per-gram scale of metal terms
     for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)wPattern=std::max(wPattern,std::abs(d.value[i][j])/scale);
     for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j){double sum=0,mag=0;
       for(std::size_t a=0;a<G;++a){sum+=Zg[a]/s.Z*d.gradient[2+a][i][j];mag=std::max(mag,std::abs(d.gradient[2+a][i][j]));}
       wWeighted=std::max(wWeighted,std::abs(sum)/std::max(mag,constants::R_gas));
       wPattern=std::max({wPattern,std::abs(d.gradient[0][i][j])/constants::R_gas,std::abs(d.gradient[1][i][j])/constants::R_gas});}}
    // Departed state: Fe group x1.5, residual compensates (total Z fixed); C and N from a CN-processed ledger split.
    auto z=Zg;const double dfe=.5*z[4];z[4]+=dfe;z[5]-=dfe;std::swap(z[0],z[1]);   // swap C/N masses as a crude processed ledger
    // Difference checks at moderate light fractions (central differences of tiny X, Y3 are roundoff-limited:
    // dF is a difference of two potentials of order R*Ye*eta); the analytic chain rule is the same at any fraction.
    MetalGroupState m{1e-3,1e-4,z};const auto d=metal_group_free_energy_correction(s.T,s.rho,m,def);
    // (1) thermal entries vs differences of lower entries
    {const double h=1e-4;
     const auto tp=metal_group_free_energy_correction(s.T*std::exp(h),s.rho,m,def),tm=metal_group_free_energy_correction(s.T*std::exp(-h),s.rho,m,def);
     const auto rp=metal_group_free_energy_correction(s.T,s.rho*std::exp(h),m,def),rm=metal_group_free_energy_correction(s.T,s.rho*std::exp(-h),m,def);
     double sc=0;for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)sc=std::max(sc,std::abs(d.value[i][j]));
     for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j){
       wThermal=std::max(wThermal,std::abs((tp.value[i][j]-tm.value[i][j])/(2*h)-d.value[i+1][j])/sc);
       wThermal=std::max(wThermal,std::abs((rp.value[i][j]-rm.value[i][j])/(2*h)-d.value[i][j+1])/sc);}
     // composition-gradient thermal entries too
     for(std::size_t v=0;v<2+G;++v)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j){
       double gs=0;for(unsigned a=0;a<3;++a)for(unsigned b=0;a+b<=2;++b)gs=std::max(gs,std::abs(d.gradient[v][a][b]));
       wThermal=std::max(wThermal,std::abs((tp.gradient[v][i][j]-tm.gradient[v][i][j])/(2*h)-d.gradient[v][i+1][j])/gs);
       wThermal=std::max(wThermal,std::abs((rp.gradient[v][i][j]-rm.gradient[v][i][j])/(2*h)-d.gradient[v][i][j+1])/gs);}}
    // (2) composition gradient and Hessian vs central differences
    for(std::size_t v=0;v<2+G;++v){
      auto shifted=[&](double hh){MetalGroupState q=m;if(v==0)q.X+=hh;else if(v==1)q.Y3+=hh;else q.Zg[v-2]+=hh;return metal_group_free_energy_correction(s.T,s.rho,q,def);};
      const double base=v==0?m.X:(v==1?m.Y3:z[v-2]),hh=1e-3*base;
      const auto p=shifted(hh),q=shifted(-hh);
      double gs=0;for(std::size_t w=0;w<2+G;++w)gs=std::max(gs,std::abs(d.gradient[w][0][0]));
      for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j){
        double ref=0;for(std::size_t w=0;w<2+G;++w)ref=std::max(ref,std::abs(d.gradient[w][i][j]));
        wGrad=std::max(wGrad,std::abs((p.value[i][j]-q.value[i][j])/(2*hh)-d.gradient[v][i][j])/std::max(ref,1e-300));}
      for(std::size_t w=0;w<2+G;++w)for(unsigned i=0;i<2;++i)for(unsigned j=0;i+j<=1;++j){
        const double fd=(p.gradient[w][i][j]-q.gradient[w][i][j])/(2*hh),an=d.hessian[v][w][i][j];
        double hs=0;for(std::size_t a2=0;a2<2+G;++a2)for(std::size_t b2=0;b2<2+G;++b2)hs=std::max(hs,std::abs(d.hessian[a2][b2][i][j]));
        const double err=std::abs(fd-an)/hs;
        wHess=std::max(wHess,err);}
    }
    // (4) identical groups: split Fe into two equal halves -> equal gradients
    {auto sdef=def;sdef.groups.insert(sdef.groups.begin()+4,sdef.groups[4]);auto zz=z;zz[4]*=.5;zz.insert(zz.begin()+4,zz[4]);
     MetalGroupState q{s.X,s.Y3,zz};const auto e=metal_group_free_energy_correction(s.T,s.rho,q,sdef);
     for(unsigned i=0;i<3;++i)for(unsigned j=0;i+j<=2;++j)wSym=std::max(wSym,std::abs(e.gradient[6][i][j]-e.gradient[7][i][j])/std::max(1.,std::abs(e.gradient[6][i][j])));}
  }
  // (5) exact FD electrons (ElectronGas) vs the production dense-core Sommerfeld electrons (through T^2), per gram.
  {const double T=2.03e5,rho=5.06e4;Composition c=solar_scaled(0,.136);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
   const auto som=cold_helium_component_jet(0,T,rho,c);
   const auto e=ElectronGas().eval_with_derivatives(T,rho,c);
   const double fd00=e.E/T-e.S,fd10=-e.E/T,fd01=e.P/(rho*T);
   wElec=std::max({std::abs(fd00/som[0][0]-1),std::abs(fd10/som[1][0]-1),std::abs(fd01/som[0][1]-1)});
   std::printf("electrons at the 835.7 K centre: exact FD vs Sommerfeld F/T %.2e, E %.2e, P %.2e (relative)\n",
     std::abs(fd00/som[0][0]-1),std::abs(fd10/som[1][0]-1),std::abs(fd01/som[0][1]-1));}
  // Correction size for a departure (Fe x1.5 compensated by the residual, C/N masses swapped): the error a fixed-pattern
  // EOS would make, as dP/P_e, dU per gram relative to the electron energy, and the Fe-group potential shift / (R T).
  for(const auto& s:st){std::vector<double> Zg;const auto def=pattern_groups(s.Z,Zg);auto z=Zg;const double dfe=.5*z[4];z[4]+=dfe;z[5]-=dfe;std::swap(z[0],z[1]);
    MetalGroupState m{s.X,s.Y3,z};const auto d=metal_group_free_energy_correction(s.T,s.rho,m,def);
    Composition c=solar_scaled(s.X,s.Z);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;c.X[1]=s.Y3;c.X[2]-=s.Y3;
    const auto e=ElectronGas().eval(s.T,s.rho,c);
    std::printf("T %.3g rho %.3g Z %.3g: dP/P_e %.2e  dU/E_e %.2e  dmu_Fe/(RT) %.3e  (scales with Z)\n",s.T,s.rho,s.Z,
      s.rho*s.T*d.value[0][1]/e.P,-s.T*d.value[1][0]/e.E,s.T*d.gradient[6][0][0]/(constants::R_gas*s.T));}
  // (6) ledger groups on actual checkpoint compositions: exact bookkeeping, and the size of dF the fixed pattern omits.
  {const double y[3]={2.9747e-6,8.5782e-7,2.3683e-3};   // 846.5 K centre ledger (mol/g)
   Composition c=solar_scaled(2.1e-8,.13619);c.basis=AbundanceBasis::baryon_mass;c.metal_inventory=MetalInventory::gs98;
   c.X[1]=9.5e-15;c.X[2]-=9.5e-15;c.cn_molality=std::array<double,3>{y[0],y[1],y[2]};c.cn_mass_convention=CNMassConvention::explicit_metal_mass;
   std::vector<double> Zg;const auto def=ledger_metal_groups(c,Zg,1.1052e-6,54);
   double sum=0;for(double z:Zg)sum+=z;
   const double mC=12*y[0]+13*y[1],mN=14*y[2];
   const double book=std::max({std::abs(sum/c.Z()-1),std::abs(Zg[0]/mC-1),std::abs(Zg[1]/mN-1)});
   check(book<1e-14,"ledger group bookkeeping",book);
   MetalGroupState m{1e-3,1e-4,Zg};const auto d=metal_group_free_energy_correction(2.076e5,50625,m,def);
   const auto e=ElectronGas().eval(2.076e5,50625,c);
   std::printf("ledger groups at the 846.5 K centre (C %.3e N %.3e O %.3e Ne %.3e Fe %.3e R %.3e Pb %.3e): bookkeeping %.1e; "
     "dP/P_e %.2e, dU/E_e %.2e vs the GS98 pattern\n",Zg[0],Zg[1],Zg[2],Zg[3],Zg[4],Zg[5],Zg[6],book,
     50625*2.076e5*d.value[0][1]/e.P,-2.076e5*d.value[1][0]/e.E);}
  // The material and phase difference share one fixed C/N reference.
  // Burning C into N must not leave an unmatched liquid term in the solid.
  {
    auto c=solar_scaled(2e-8,.136);c.basis=AbundanceBasis::baryon_mass;
    c.metal_inventory=MetalInventory::gs98;c.X[1]=1e-14;c.X[2]-=c.X[1];
    c.cn_molality=std::array<double,3>{3e-6,8e-7,.0023};
    c.cn_mass_convention=CNMassConvention::explicit_metal_mass;
    c.inert_group_shares=std::array<double,4>{.436,.109,.272,.183};
    MetalGroupPotentialOptions o;o.liquid_continuation_gamma=200.;
    const auto reference=inert_group_eos_correction(1.5e4,5e4,c,10,o);
    for(double carbon:{1e-5,1e-12,0.}) {
      auto changed=c;changed.cn_molality=std::array<double,3>{carbon,0.,.0025};
      const auto result=inert_group_eos_correction(1.5e4,5e4,changed,10,o);
      double error=0;
      for(std::size_t k=0;k<10;++k)for(unsigned i=0;i<4;++i)for(unsigned j=0;i+j<=3;++j)
        error=std::max(error,std::abs(result[k][i][j]-reference[k][i][j])/std::max(1.,std::abs(reference[k][i][j])));
      check(error<1e-12,"group material keeps its fixed C/N reference",error);
    }
  }
  std::printf("metal group potential: pattern %.2e, weighted gradient %.2e, thermal %.2e, composition gradient %.2e, Hessian %.2e, identical %.2e\n",
    wPattern,wWeighted,wThermal,wGrad,wHess,wSym);
  check(wPattern<1e-12,"zero correction at the pattern",wPattern);
  check(wWeighted<1e-12,"weighted group gradient vanishes at the pattern",wWeighted);
  check(wThermal<1e-5,"thermal entries vs differences",wThermal);
  check(wGrad<1e-6,"composition gradient vs differences",wGrad);
  check(wHess<1e-5,"composition Hessian vs differences",wHess);
  check(wSym<1e-12,"identical groups",wSym);
  check(wElec<1e-3,"FD electrons agree with the degenerate core form",wElec);
  std::printf("failures %d\n",failures);return failures?1:0;
}

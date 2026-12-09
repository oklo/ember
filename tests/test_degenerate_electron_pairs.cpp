#include "ember/collision_transport.hpp"
#include "ember/constants.hpp"
#include <numbers>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
using namespace ember;
int main(int argc,char**argv)try{
 std::ifstream in(argv[1]);std::string magic;unsigned nx,ny;in>>magic>>nx>>ny;std::vector<double> tx(nx);for(auto& x:tx)in>>x;const double table_max=tx.back();
 ScreenedCollisionTransport full(argv[1]),limit(argv[1],ScreenedCollisionTransport::ElectronPairs::degenerate_limit);
 constexpr double me=9.1093837015e-28,kb=1.380649e-16,hbar=1.054571817e-27,pi=std::numbers::pi,amu=1.66053906660e-24;
 double maxdifference=0,maxderivative=0;unsigned cold=0,refused=0;
 std::cout<<std::setprecision(17);
 for(double eta:{500.,512.001,700.,1023.999,1024.001,2048.,4090.,8192.,32768.,65000.})
 for(double q:{10.,20.,39.,60.,80.}) {
  if(eta>table_max && q>40)continue;
  const double T=2.6e8/eta,X=.5,Y3=.01,Z=.0,Ye=X+2*Y3/3+.5*(1-X-Y3);
  const double F=2*std::pow(eta,1.5)/3+pi*pi/(12*std::sqrt(eta))+7*std::pow(pi,4)/(960*std::pow(eta,2.5));
  const double rho=std::pow(2*me*kb*T,1.5)/(2*pi*pi*std::pow(hbar,3))*F*amu/Ye;
  const double length=std::sqrt(q/eta*hbar*hbar/(8*me*kb*T));
  auto a=limit.bulk_metal_derivatives(T,rho,X,Y3,Z,length);
  if(!(a.value.conductivity>0) || std::abs(a.value.eta/eta-1)>1e-10)throw std::runtime_error("bad degenerate state");
  double difference=0;
  if(eta<=table_max && q/eta>=.005){auto b=full.bulk_metal_eval(T,rho,X,Y3,Z,length);
   for(unsigned i=0;i<4;++i)for(unsigned j=0;j<4;++j)if(b.active_species[std::min(i,2u)] || i==3){
    double norm=std::sqrt(std::abs(b.mobility[i][i]*b.mobility[j][j]));if(norm>0)difference=std::max(difference,std::abs(a.value.mobility[i][j]-b.mobility[i][j])/norm);}
   difference=std::max(difference,std::abs(a.value.conductivity/b.conductivity-1));maxdifference=std::max(maxdifference,difference);
  }else ++cold;
  const double h=2e-5;double de=0;
  for(unsigned k:{0u,1u,5u}){
   auto value=[&](double s){return limit.bulk_metal_eval(T*std::exp(k==0?s*h:0),rho*std::exp(k==1?s*h:0),X,Y3,Z,length*std::exp(k==5?s*h:0));};
   auto p=value(1),m=value(-1);de=std::max(de,std::abs((p.conductivity-m.conductivity)/(2*h)-a.partials[k].conductivity)/a.value.conductivity);
  }
  maxderivative=std::max(maxderivative,de);
  std::cout<<"{\"eta\":"<<eta<<",\"q\":"<<q<<",\"T\":"<<T<<",\"rho\":"<<rho<<",\"length\":"<<length<<",\"difference\":"<<difference<<",\"derivative_error\":"<<de<<"}\n";
 }
 // Cached derivatives must still enforce the new screening boundary.
 {
  constexpr double eta=8192,T=2.6e8/eta,X=.5,Y3=.01,Ye=X+2*Y3/3+.5*(1-X-Y3);
  const double F=2*std::pow(eta,1.5)/3+pi*pi/(12*std::sqrt(eta));
  const double rho=std::pow(2*me*kb*T,1.5)/(2*pi*pi*std::pow(hbar,3))*F*amu/Ye;
  const double length=std::sqrt(40*std::exp(-2e-5)/eta*hbar*hbar/(8*me*kb*T));
  CollisionTaylorCache cache(1e-4,1,true);
  cache.value(limit,0,T,rho,X,Y3,0,length);
  bool rejected=false;
  try{cache.value(limit,0,T,rho,X,Y3,0,length*std::exp(2e-5));}catch(const std::domain_error&){rejected=true;}
  if(!rejected)throw std::runtime_error("reuse bypassed pair-approximation domain");
 }
 // A high-degeneracy query outside the assessed screening range must fail.
 try{limit.bulk_metal_eval(1000,1e7,.5,.01,0,1e-8);}catch(const std::exception&){++refused;}
 std::cerr<<"max response difference "<<maxdifference<<" derivative "<<maxderivative<<" cold queries "<<cold<<" refused "<<refused<<'\n';
 return maxdifference>.001 || maxderivative>.001 || cold==0 || refused==0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}

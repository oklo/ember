#pragma once
// v2 (solar-grid-v2-dec07) hot post-main-sequence boundary block.
// One rectangular table of tau=100 columns for hydrogen-rich, metal-poor surfaces that the archived
// corridor tables do not cover (Teff 3800 K upward, log g 4.4-5.4, X 0.70 to pure, Z 0 to 0.003).
// File (text, written by hot-boundary/assemble.py):
//   line 1: nX nZ nT nG
//   line 2: X nodes (a value >= 1 means "pure": X = 1-Z)
//   line 3: Z nodes        line 4: Teff nodes (K)        line 5: log10 g nodes
//   then nX*nZ*nT*nG rows "ln T  ln P" (P includes radiation), g fastest, then Teff, Z, X.
// Interpolation: C1 cubic (Catmull-Rom) in ln Teff and log g, linear in sqrt(Z) and in X.
// weight() is 1 well inside the block and falls smoothly to 0 at its faces, so the caller can blend
// it with the older rules without a step.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace ember {
class V2HotBlock {
 public:
  struct Value {double lnT{},lnP{},dlnT_dlnTeff{},dlnT_dlng{},dlnP_dlnTeff{},dlnP_dlng{};};
  struct Weight {double w{},dw_dlnTeff{},dw_dlng{};};
  explicit V2HotBlock(const std::string& path) {
    std::ifstream in(path);
    std::size_t nx,nz,nt,ng;
    if(!(in>>nx>>nz>>nt>>ng) || nx<2 || nz<2 || nt<4 || ng<4)throw std::runtime_error("V2HotBlock: bad header in "+path);
    x_.resize(nx);z_.resize(nz);t_.resize(nt);g_.resize(ng);
    for(auto& v:x_)in>>v;
    for(auto& v:z_){in>>v;v=std::sqrt(v);}
    for(auto& v:t_){in>>v;v=std::log(v);}
    for(auto& v:g_){in>>v;v*=std::log(10.);}
    data_.resize(nx*nz*nt*ng);
    for(auto& v:data_)in>>v[0]>>v[1];
    if(!in)throw std::runtime_error("V2HotBlock: truncated table "+path);
    for(const auto* a:{&z_,&t_,&g_})for(std::size_t i=1;i<a->size();++i)
      if(!((*a)[i]>(*a)[i-1]))throw std::runtime_error("V2HotBlock: unordered axis in "+path);
  }
  // Smooth 0..1 membership. X ramps over [x_low-0.10, x_low-0.04] (the block is evaluated with X held
  // at its lowest node there); Z over the top sixth of its range; Teff and g over margins inside the
  // outer nodes.
  Weight weight(double Teff,double gravity,double X,double Z) const {
    const double lt=std::log(Teff),lg=std::log(gravity);
    const double zs=std::sqrt(std::max(Z,0.)),ztop=z_.back()*z_.back();
    const auto rise=[](double v,double lo,double hi,double& d) {
      d=0;if(v<=lo)return 0.;if(v>=hi)return 1.;
      const double u=(v-lo)/(hi-lo);d=30*u*u*(1-u)*(1-u)/(hi-lo);return u*u*u*(10+u*(-15+6*u));
    };
    double d;
    const double wx=rise(X,x_.front()-.10,x_.front()-.04,d);
    const double wz=1-rise(zs*zs,ztop*5./6.,ztop,d);
    const double mt=.5*(t_[1]-t_[0]),mg=.4*(g_[1]-g_[0]);
    double dt1,dt2,dg1,dg2;
    const double a=rise(lt,t_.front(),t_.front()+mt,dt1),b=1-rise(lt,t_.back()-mt,t_.back(),dt2);
    const double e=rise(lg,g_.front(),g_.front()+mg,dg1),f=1-rise(lg,g_.back()-mg,g_.back(),dg2);
    const double other=wx*wz;
    return {other*a*b*e*f,other*(dt1*b-a*dt2)*e*f,other*a*b*(dg1*f-e*dg2)};
  }
  Value eval(double Teff,double gravity,double X,double Z) const {
    const double lt=std::clamp(std::log(Teff),t_.front(),t_.back());
    const double lg=std::clamp(std::log(gravity),g_.front(),g_.back());
    const double zs=std::clamp(std::sqrt(std::max(Z,0.)),z_.front(),z_.back());
    std::size_t iz=0;while(iz+2<z_.size() && zs>z_[iz+1])++iz;
    const double fz=(zs-z_[iz])/(z_[iz+1]-z_[iz]);
    // X nodes depend on Z only through the "pure" node, 1-Z.
    const auto xnode=[&](std::size_t i){return x_[i]>=1?1-Z:x_[i];};
    const double x=std::clamp(X,xnode(0),xnode(x_.size()-1));
    std::size_t ix=0;while(ix+2<x_.size() && x>xnode(ix+1))++ix;
    const double fx=(x-xnode(ix))/(xnode(ix+1)-xnode(ix));
    Value out{};
    for(int dx=0;dx<2;++dx)for(int dz=0;dz<2;++dz) {
      const double w=(dx?fx:1-fx)*(dz?fz:1-fz);
      if(w==0)continue;
      const auto v=plane(ix+dx,iz+dz,lt,lg);
      out.lnT+=w*v.lnT;out.lnP+=w*v.lnP;
      out.dlnT_dlnTeff+=w*v.dlnT_dlnTeff;out.dlnT_dlng+=w*v.dlnT_dlng;
      out.dlnP_dlnTeff+=w*v.dlnP_dlnTeff;out.dlnP_dlng+=w*v.dlnP_dlng;
    }
    return out;
  }
 private:
  // Catmull-Rom weights and their derivatives for a possibly non-uniform axis.
  static void cubic(const std::vector<double>& a,double v,std::size_t& first,std::array<double,4>& w,std::array<double,4>& d) {
    std::size_t i=0;while(i+2<a.size() && v>a[i+1])++i;
    const double h=a[i+1]-a[i],u=(v-a[i])/h;
    const double h00=(1+2*u)*(1-u)*(1-u),h10=u*(1-u)*(1-u),h01=u*u*(3-2*u),h11=u*u*(u-1);
    const double g00=6*u*(u-1),g10=(1-u)*(1-3*u),g01=-g00,g11=u*(3*u-2);
    // Node slopes: centred differences inside, one-sided at the ends.
    const bool lo=i>0,hi=i+2<a.size();
    const double hl=lo?a[i+1]-a[i-1]:h,hr=hi?a[i+2]-a[i]:h;
    w={0,0,0,0};d={0,0,0,0};
    // value terms on nodes i, i+1
    w[1]+=h00;w[2]+=h01;d[1]+=g00/h;d[2]+=g01/h;
    // slope at node i: (y[i+1]-y[i-1])/hl or (y[i+1]-y[i])/h
    const double s0=h10*h,ds0=g10,s1=h11*h,ds1=g11;
    if(lo){w[2]+=s0/hl;w[0]-=s0/hl;d[2]+=ds0/hl;d[0]-=ds0/hl;}
    else {w[2]+=s0/h;w[1]-=s0/h;d[2]+=ds0/h;d[1]-=ds0/h;}
    if(hi){w[3]+=s1/hr;w[1]-=s1/hr;d[3]+=ds1/hr;d[1]-=ds1/hr;}
    else {w[2]+=s1/h;w[1]-=s1/h;d[2]+=ds1/h;d[1]-=ds1/h;}
    first=i;   // weights apply to nodes first-1 .. first+2 (absent ones have zero weight)
  }
  Value plane(std::size_t ix,std::size_t iz,double lt,double lg) const {
    std::size_t it,ig;std::array<double,4> wt,dt,wg,dg;
    cubic(t_,lt,it,wt,dt);cubic(g_,lg,ig,wg,dg);
    Value v{};
    for(int a=0;a<4;++a) {
      if(wt[a]==0 && dt[a]==0)continue;
      const std::size_t jt=it+a-1;
      for(int b=0;b<4;++b) {
        if(wg[b]==0 && dg[b]==0)continue;
        const auto& y=data_[((ix*z_.size()+iz)*t_.size()+jt)*g_.size()+(ig+b-1)];
        v.lnT+=wt[a]*wg[b]*y[0];v.lnP+=wt[a]*wg[b]*y[1];
        v.dlnT_dlnTeff+=dt[a]*wg[b]*y[0];v.dlnP_dlnTeff+=dt[a]*wg[b]*y[1];
        v.dlnT_dlng+=wt[a]*dg[b]*y[0];v.dlnP_dlng+=wt[a]*dg[b]*y[1];
      }
    }
    return v;
  }
  std::vector<double> x_,z_,t_,g_;
  std::vector<std::array<double,2>> data_;
};
} // namespace ember

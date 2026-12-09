#pragma once
// v2 (solar-grid-v2-dec07) edge rule for the complete table boundary.
// The archived tables are narrow corridors around one reference star (0.10 Msun at Z=0.02; below
// about 1400 K they cover only log g near 6.5). When a lookup falls outside them, in this order:
//  1. Surface He3 above 0.003 (the limit of the measured metal response) is counted as He4 in the
//     T/P lookup.
//  2. The boundary is taken at an edge of coverage near in (Teff, g), within 0.08 dex in Teff and
//     0.16 dex in gravity, and T and P are continued to the requested point with the logarithmic
//     slopes the tables give at that edge.
//  3. Gravity is continued the same way out to 1 dex (with a Teff offset up to 0.08 dex where
//     needed), so that one table family serves every mass of the grid as a power law in g.
//  4. The hydrogen fraction is held at the nearest table edge within 0.15 (helium-4 making up the
//     difference), with 2 again; for surfaces above 98.5% hydrogen, at 100%, 99.5% or 99% with 3.
// Density always uses the actual composition. Edges are located by bisection so the continuation
// varies smoothly. Beyond that reach the original error stands.
#include "ember/atmosphere.hpp"
#include "ember/atmosphere_v2_hot_block.hpp"
#include "ember/eos.hpp"
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <optional>
#include <stdexcept>
namespace ember {
class V2EdgeAtmosphere final : public Atmosphere {
 public:
  V2EdgeAtmosphere(const PressureDensity& eos,const Atmosphere& source):eos_(eos),source_(source){}
  // Optional hot post-main-sequence block (atmosphere_v2_hot_block.hpp). Inside it the block is the
  // boundary; across its faces it is blended with the older rules in ln T and ln P, derivatives included.
  void set_hot_block(const V2HotBlock* block) {block_=block;}
  AtmosphereState eval(double Teff,double gravity,const Composition& c) const override {
    if(block_ && Teff>0 && gravity>0 && std::isfinite(Teff) && std::isfinite(gravity)) {
      const auto w=block_->weight(Teff,gravity,c.X[0],c.Z());
      if(w.w>0) {
        const auto v=block_->eval(Teff,gravity,c.X[0],c.Z());
        AtmosphereState s{};s.tau=100;
        double lnT=v.lnT,lnP=v.lnP;
        s.dlnT_dlnTeff=v.dlnT_dlnTeff;s.dlnT_dlng=v.dlnT_dlng;s.dlnP_dlnTeff=v.dlnP_dlnTeff;s.dlnP_dlng=v.dlnP_dlng;
        if(w.w<1) {
          std::optional<AtmosphereState> old;
          try {old=tables(Teff,gravity,c);}
          catch(const std::domain_error&) {if(w.w<.5)throw;}   // no older rule to blend with: the block stands alone
          if(old) {
            const auto f=[](double x){return std::isfinite(x)?x:0.;};
            const double oT=std::log(old->T),oP=std::log(old->P),k=1-w.w;
            s.dlnT_dlnTeff=w.w*v.dlnT_dlnTeff+k*f(old->dlnT_dlnTeff)+w.dw_dlnTeff*(v.lnT-oT);
            s.dlnT_dlng=w.w*v.dlnT_dlng+k*f(old->dlnT_dlng)+w.dw_dlng*(v.lnT-oT);
            s.dlnP_dlnTeff=w.w*v.dlnP_dlnTeff+k*f(old->dlnP_dlnTeff)+w.dw_dlnTeff*(v.lnP-oP);
            s.dlnP_dlng=w.w*v.dlnP_dlng+k*f(old->dlnP_dlng)+w.dw_dlng*(v.lnP-oP);
            lnT=w.w*v.lnT+k*oT;lnP=w.w*v.lnP+k*oP;s.tau=old->tau;s.depth=old->depth;s.rho=old->rho;
          }
        }
        s.T=std::exp(lnT);s.P=std::exp(lnP);
        s.Pgas=s.P-constants::a_rad*std::pow(s.T,4)/3;s.rho=eos_.rho_from_PT(s.T,s.P,c,s.rho);
        if(!used_block_.exchange(true))
          std::cerr<<"v2 hot block first used: Teff="<<Teff<<" log g="<<std::log10(gravity)<<" XH="<<c.X[0]
                   <<" Z="<<c.Z()<<" weight="<<w.w<<"\n";
        return s;
      }
    }
    return tables(Teff,gravity,c);
  }
  AtmosphereState tables(double Teff,double gravity,const Composition& c) const {
    try {return source_.eval(Teff,gravity,c);}
    catch(const std::domain_error&) {
      if(!(Teff>0) || !(gravity>0) || !std::isfinite(Teff) || !std::isfinite(gravity))throw;
      Composition lookup=c;
      if(lookup.X[1]>maximum_he3) {
        lookup.X[2]+=lookup.X[1]-maximum_he3;lookup.X[1]=maximum_he3;
        if(auto s=direct(Teff,gravity,lookup))return finish(*s,Teff,gravity,0,0,c,"He3 capped");
      }
      if(auto s=near(Teff,gravity,lookup,c,"edge"))return *s;
      // The pure-hydrogen route that served this thread last is tried before the long searches below:
      // they cost thousands of failed lookups per call, and alternating routes steps the boundary.
      thread_local double far_x=-1;
      if(far_x>=0 && c.X[0]>.985)
        if(auto s=far(Teff,gravity,shifted_to(lookup,far_x),c,"hydrogen fraction shifted, gravity continued"))return *s;
      // Hydrogen fraction: the nearest covered value within 0.15, helium-4 making up the difference.
      const auto shifted=[&](double xh) {
        Composition s=lookup;const double d=xh-s.X[0];
        if(d>0){const double take=std::min(d,s.X[2]);s.X[2]-=take;s.X[0]+=take;
          if(xh>=1){for(std::size_t k=1;k<s.X.size();++k)s.X[k]=0;s.X[0]=1;}}
        else {s.X[0]+=d;s.X[2]-=d;}
        return s;
      };
      const auto at=[&](double xh) {
        auto s=direct(Teff,gravity,shifted(xh));
        if(s)return std::optional<AtmosphereState>(finish(*s,Teff,gravity,0,0,c,"hydrogen fraction held at table edge"));
        if(auto n=near(Teff,gravity,shifted(xh),c,"hydrogen fraction held at table edge, edge"))return n;
        return corner(Teff,gravity,shifted(xh),c,"hydrogen fraction held at table edge, corner");
      };
      // The edge found last time by this thread is usually still the one.
      if(const double h=x_hint();h>=0 && std::abs(h-c.X[0])<=.15)
        if(auto s=at(h))return *s;
      if(auto s=far(Teff,gravity,lookup,c,"gravity continued"))return *s;
      for(int k=1;k<=30;++k)
        for(int sign:{1,-1}) {
          const double xh=std::min(1.,c.X[0]+.005*k*sign);
          if(xh<=0 || (sign>0 && c.X[0]+.005*(k-1)>=1))continue;
          auto found=at(xh);
          if(!found)continue;
          double low=c.X[0]+.005*(k-1)*sign,high=xh; // bisect to the edge in hydrogen fraction
          for(int i=0;i<10;++i) {
            const double middle=.5*(low+high);
            if(auto s=at(middle)){high=middle;found=s;}else low=middle;
          }
          x_hint()=high;return *found;
        }
      if(c.X[0]>.985)
        for(double xh:{1.,.995,.99})
          if(auto s=far(Teff,gravity,shifted(xh),c,"hydrogen fraction shifted, gravity continued")){far_x=xh;return *s;}
      if(auto s=corner(Teff,gravity,lookup,c,"corner"))return *s;
      throw;
    }
  }
  const char* name() const override {return "v2 edge-continued table boundary";}
 private:
  static constexpr double maximum_he3=.003;
  std::optional<AtmosphereState> direct(double Teff,double gravity,const Composition& c) const {
    try {return source_.eval(Teff,gravity,c);}
    catch(const std::domain_error&) {return std::nullopt;}
  }
  // The requested point is not covered and the point offset by (dt, dg) in ln Teff, ln g may be.
  // Bisect back along that ray to the edge of coverage and continue from there.
  std::optional<AtmosphereState> ray(double Teff,double gravity,const Composition& lookup,const Composition& c,
                                     double dt,double dg,const char* what,bool secant=false) const {
    auto found=direct(Teff*std::exp(dt),gravity*std::exp(dg),lookup);
    if(!found)return std::nullopt;
    double low=0,high=1;
    for(int i=0;i<22;++i) {
      const double middle=.5*(low+high);
      if(auto s=direct(Teff*std::exp(middle*dt),gravity*std::exp(middle*dg),lookup)){high=middle;found=s;}
      else low=middle;
    }
    dt*=high;dg*=high;
    const auto slope=[](double v){return std::isfinite(v)?v:0.;};
    auto s=*found;
    bool done=false;
    if(secant && dg!=0) {
      // Long reach in gravity. A table's local slope jumps at its nodes, and over a long reach that
      // makes the continued boundary jump too. Use the secant slope across a fixed gravity interval
      // inside the table, and carry its Teff dependence into the derivatives, so the continuation
      // is as smooth as the table and consistent with the Jacobian the solver is given.
      const double inward=dg>0?1.:-1.,lever=-dg;
      for(double width:{.25,.1,.04}) {
        const double w=inward*width*std::log(10.);
        const auto b=direct(Teff*std::exp(dt),gravity*std::exp(dg+w),lookup);
        if(!b)continue;
        const double sT=std::log(b->T/s.T)/w,sP=std::log(b->P/s.P)/w;
        const double tT=slope(s.dlnT_dlnTeff),tP=slope(s.dlnP_dlnTeff);
        // Teff slope of the gravity-continued boundary. With a Teff offset the anchor is pinned at
        // the table's Teff edge; continuing from there with this same slope keeps value and slope
        // continuous where the table's Teff axis ends.
        // The table's secant slope is trusted for 1 dex. Beyond that its Teff dependence, multiplied by
        // the reach, turns unphysical (boundary temperature falling as Teff rises by log g 3), so the
        // remainder uses a fixed scaling: temperature independent of gravity, pressure as g^(2/3).
        const double reach=std::log(10.),held=std::clamp(lever,-reach,reach),extra=lever-held;
        const double cT=(slope(b->dlnT_dlnTeff)-tT)/w,cP=(slope(b->dlnP_dlnTeff)-tP)/w;
        const double dT=tT+cT*held,dP=tP+cP*held;
        s.T*=std::exp(sT*held-dT*dt);
        s.P*=std::exp(sP*held+2./3.*extra-dP*dt);
        s.dlnT_dlnTeff=dT;s.dlnP_dlnTeff=dP;
        s.dlnT_dlng=extra!=0?0.:sT-cT*dt;s.dlnP_dlng=extra!=0?2./3.:sP-cP*dt;
        done=true;break;
      }
    }
    if(!done) {
      s.T*=std::exp(-slope(s.dlnT_dlnTeff)*dt-slope(s.dlnT_dlng)*dg);
      s.P*=std::exp(-slope(s.dlnP_dlnTeff)*dt-slope(s.dlnP_dlng)*dg);
    }
    const double pr=constants::a_rad*std::pow(s.T,4)/3;
    if(!(s.P>pr) || !std::isfinite(s.P))return std::nullopt;
    // A continuation that changes temperature by more than e, or pressure by more than e^8, is noise.
    if(!(std::abs(std::log(s.T/found->T))<1.) || !(std::abs(std::log(s.P/found->P))<8.))return std::nullopt;
    hint()=dg;
    return finish(s,Teff,gravity,dt/std::log(10.),dg/std::log(10.),c,what);
  }
  // Gravity offset of the last edge found by this thread: the next lookup is usually beside it.
  static double& hint() {thread_local double value=0;return value;}
  static double& x_hint() {thread_local double value=-1;return value;}
  std::optional<AtmosphereState> near(double Teff,double gravity,const Composition& lookup,const Composition& c,
                                      const char* what) const {
    static constexpr int directions[8][2]={{1,0},{-1,0},{0,1},{0,-1},{1,1},{1,-1},{-1,1},{-1,-1}};
    const double ln10=std::log(10.);
    // Axis directions only. A surface that needs both a Teff and a gravity offset goes to far(),
    // which keeps the Teff offset minimal; a diagonal anchor here sat up to 0.08 dex away in Teff and
    // met far() with a 14 per cent pressure step (0.12 Msun pinned at 4515 K, Dec 8).
    for(int ring=1;ring<=8;++ring)
      for(int k=0;k<4;++k)
        if(auto s=ray(Teff,gravity,lookup,c,.01*ring*directions[k][0]*ln10,.02*ring*directions[k][1]*ln10,what,true))return s;
    return std::nullopt;
  }
  // Last resort: a diagonal anchor within 0.08 dex Teff and 0.16 dex gravity. Not smooth where it
  // meets the other rules, so it is tried only after they fail.
  std::optional<AtmosphereState> corner(double Teff,double gravity,const Composition& lookup,const Composition& c,
                                        const char* what) const {
    static constexpr int directions[4][2]={{1,1},{1,-1},{-1,1},{-1,-1}};
    const double ln10=std::log(10.);
    for(int ring=1;ring<=8;++ring)
      for(const auto& d:directions)
        if(auto s=ray(Teff,gravity,lookup,c,.01*ring*d[0]*ln10,.02*ring*d[1]*ln10,what))return s;
    return std::nullopt;
  }
  // Gravity alone, to 1 dex. The cold tables cover a band thinner than 0.01 dex in places.
  static Composition shifted_to(const Composition& lookup,double xh) {
    Composition s=lookup;const double d=xh-s.X[0];
    if(d>0){const double take=std::min(d,s.X[2]);s.X[2]-=take;s.X[0]+=take;
      if(xh>=1){for(std::size_t k=1;k<s.X.size();++k)s.X[k]=0;s.X[0]=1;}}
    else {s.X[0]+=d;s.X[2]-=d;}
    return s;
  }
  // Anchor at the table corner: the smallest Teff offset toward dtmax that is covered at gravity
  // offset dg, then the smallest gravity offset covered at that Teff. Both found by bisection, so the
  // anchor moves continuously with the surface.
  std::optional<AtmosphereState> pinned(double Teff,double gravity,const Composition& lookup,const Composition& c,
                                        double dg,double dtmax,const char* what) const {
    if(!direct(Teff*std::exp(dtmax),gravity*std::exp(dg),lookup))return std::nullopt;
    double low=0,high=1;
    for(int i=0;i<24;++i) {
      const double middle=.5*(low+high);
      if(direct(Teff*std::exp(middle*dtmax),gravity*std::exp(dg),lookup))high=middle;else low=middle;
    }
    const double dt=high*dtmax;
    double glow=0,ghigh=1;
    if(direct(Teff*std::exp(dt),gravity,lookup))ghigh=0;
    else for(int i=0;i<24;++i) {
      const double middle=.5*(glow+ghigh);
      if(direct(Teff*std::exp(dt),gravity*std::exp(middle*dg),lookup))ghigh=middle;else glow=middle;
    }
    auto s=ray(Teff,gravity,lookup,c,dt,ghigh*dg,what,true);
    if(s)teff_hint()=dt;
    return s;
  }
  // Gravity to 3 dex, with a Teff offset to 0.16 dex where needed. The cold tables cover a band
  // thinner than 0.01 dex in places, hence the fine steps over the first dex. Stars of 0.15 Msun and
  // above expand after the main sequence to log g below 4, and no table with their surface
  // composition exists below log g 4.9. Provisional beyond about 1 dex.
  std::optional<AtmosphereState> far(double Teff,double gravity,const Composition& lookup,const Composition& c,
                                     const char* what) const {
    const double ln10=std::log(10.);
    if(const double h=hint();std::abs(h)>.16*ln10) {
      const double th=teff_hint(),inside=h+(h>0?.02:-.02)*ln10;
      if(th==0) {
        for(double nudge:{1.,1.002,.998,1.005,.995})
          if(auto s=ray(Teff,gravity,lookup,c,0,h*nudge+(nudge-1)*ln10,what,true))return s;
        if(auto s=ray(Teff,gravity,lookup,c,0,inside,what,true))return s;
      }
      for(double reach:{.08,.16})
        for(double sign:{th>0?1.:-1.,th>0?-1.:1.})
          if(auto s=pinned(Teff,gravity,lookup,c,inside,sign*reach*ln10,what))return s;
    }
    // Nearest gravity first. Second pass, only if the first finds nothing: Teff offsets from 0.08 to
    // 0.16 dex (tried first, they displaced good gravity-only anchors in the cold tables).
    for(int pass=0;pass<2;++pass)
      for(int step=1;step<=500;++step) {
        const double dex=step<=400?.0025*step:1.+.02*(step-400);
        const bool offsets=step<=400?step%8==0:(step-400)%5==0;
        if(pass && !offsets)continue;
        for(int sign:{-1,1}) {
          const double dg=dex*sign*ln10;
          if(!pass)if(auto s=ray(Teff,gravity,lookup,c,0,dg,what,true)){teff_hint()=0;return s;}
          if(offsets)for(double side:{-1.,1.})
            if(auto s=pinned(Teff,gravity,lookup,c,dg,side*(pass?.16:.08)*ln10,what))return s;
        }
      }
    return std::nullopt;
  }
  static double& teff_hint() {thread_local double value=0;return value;}
  AtmosphereState finish(AtmosphereState s,double Teff,double gravity,double dt,double dg,const Composition& c,
                         const char* what) const {
    const double pr=constants::a_rad*std::pow(s.T,4)/3;
    s.Pgas=s.P-pr;s.rho=eos_.rho_from_PT(s.T,s.P,c,s.rho);
    const bool far=std::abs(dg)>.16;
    if(!(far?used_far_:used_).exchange(true))
      std::cerr<<"v2 edge rule first used"<<(far?" beyond 0.16 dex in gravity":"")<<": Teff="<<Teff<<" log g="
               <<std::log10(gravity)<<" XH="<<c.X[0]<<" edge offset dex Teff="<<dt<<" g="<<dg<<" ("<<what<<")\n";
    return s;
  }
  const PressureDensity& eos_;const Atmosphere& source_;
  const V2HotBlock* block_=nullptr;
  mutable std::atomic<bool> used_{false},used_far_{false},used_block_{false};
};
} // namespace ember

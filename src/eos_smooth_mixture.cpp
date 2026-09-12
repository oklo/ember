#include "ember/eos_smooth_mixture.hpp"
#include "ember/constants.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace ember {
namespace {
double xlogx(double n) {return n>0?n*std::log(n):0.;}
double full_mixing(const Composition& c) {
  const double n1=c.X[0],n3=c.X[1]/3,n4=c.X[2]/4;
  return constants::R_gas*(xlogx(n1)+xlogx(n3)+xlogx(n4)
      -1.5*n3*std::log(nuclides[1].A/nuclides[2].A));
}
double source_mixing(const Composition& c) {
  return constants::R_gas*(xlogx(c.X[0])+xlogx(c.X[1]/3+c.X[2]/4));
}

// Eliminate the two endpoint second derivatives with the not-a-knot
// conditions, then factor the remaining tridiagonal system once per axis.
class SplineFactor {
public:
  explicit SplineFactor(std::span<const double> x):h_(x.size()-1),d_(x.size()-2),
      upper_(x.size()-2),lower_factor_(x.size()-2) {
    if(x.size()<4)throw std::invalid_argument("composition spline needs four nodes");
    for(std::size_t i=0;i<h_.size();++i)h_[i]=x[i+1]-x[i];
    for(std::size_t k=0;k<d_.size();++k) {
      d_[k]=2*(h_[k]+h_[k+1]);upper_[k]=h_[k+1];
    }
    d_.front()+=h_[0]*(h_[0]+h_[1])/h_[1];
    upper_.front()-=h_[0]*h_[0]/h_[1];
    const auto last=h_.size()-1;
    d_.back()+=h_[last]*(h_[last-1]+h_[last])/h_[last-1];
    for(std::size_t k=1;k<d_.size();++k) {
      double lower=h_[k];
      if(k+1==d_.size())lower-=h_[last]*h_[last]/h_[last-1];
      lower_factor_[k]=lower/d_[k-1];d_[k]-=lower_factor_[k]*upper_[k-1];
    }
    for(double d:d_)if(!std::isfinite(d) || d==0)
      throw std::runtime_error("singular composition spline");
  }
  // Reuse caller-owned scratch. No heap allocation during source-node solves.
  void slopes(std::span<const double> v,std::span<double> m,std::span<double> s) const {
    const auto n=v.size();
    for(std::size_t i=1;i+1<n;++i)
      s[i]=6*((v[i+1]-v[i])/h_[i]-(v[i]-v[i-1])/h_[i-1]);
    for(std::size_t k=1;k<d_.size();++k)s[k+1]-=lower_factor_[k]*s[k];
    s[n-2]/=d_.back();
    for(std::size_t k=d_.size()-1;k>0;--k)s[k]=(s[k]-upper_[k-1]*s[k+1])/d_[k-1];
    s[0]=((h_[0]+h_[1])*s[1]-h_[0]*s[2])/h_[1];
    s[n-1]=((h_[n-3]+h_[n-2])*s[n-2]-h_[n-2]*s[n-3])/h_[n-3];
    for(std::size_t i=0;i+1<n;++i)m[i]=(v[i+1]-v[i])/h_[i]-h_[i]*(2*s[i]+s[i+1])/6;
    m[n-1]=(v[n-1]-v[n-2])/h_[n-2]+h_[n-2]*(s[n-2]+2*s[n-1])/6;
  }
private:
  std::vector<double> h_,d_,upper_,lower_factor_;
};

// H Hermite basis in order: left value, left slope, right value, right slope.
std::array<double,4> hydrogen_weights(double u,double h,unsigned d) {
  if(d==0)return {1-3*u*u+2*u*u*u,h*(u-2*u*u+u*u*u),
                  3*u*u-2*u*u*u,h*(-u*u+u*u*u)};
  if(d==1)return {(-6*u+6*u*u)/h,1-4*u+3*u*u,(6*u-6*u*u)/h,-2*u+3*u*u};
  if(d==2)return {(-6+12*u)/(h*h),(-4+6*u)/h,(6-12*u)/(h*h),(-2+6*u)/h};
  throw std::invalid_argument("unsupported composition derivative");
}
} // namespace

SmoothMetalHelmholtzEos::SmoothMetalHelmholtzEos(const std::filesystem::path& path,
    HelmholtzTableEos::Mixture mixture):residual_(path,mixture) {
  const auto nx=residual_.x_.size(),ny=residual_.y_.size();
  if(nx<4 || (ny!=3 && ny!=4))
    throw std::invalid_argument("smooth EOS requires >=4 H planes and 3 or 4 He3 planes");
  for(auto& p:residual_.tables_) {
    const double mix=source_mixing(p->composition_);
    for(auto& node:p->nodes_)if(node.valid)node.d[0]-=mix;
    auto slope=std::make_unique<HelmholtzTableEos>(*p);
    for(auto& node:slope->nodes_)node={};
    slopes_.push_back(std::move(slope));
  }
  std::map<std::pair<std::size_t,std::size_t>,SplineFactor> factors;
  std::vector<double> values(nx),derivatives(nx),seconds(nx);
  for(std::size_t iy=0;iy<ny;++iy)
    for(std::size_t node=0;node<residual_.tables_[iy]->nodes_.size();++node) {
      std::size_t begin=0;
      while(begin<nx) {
        while(begin<nx && !residual_.table(begin,iy).nodes_[node].valid)++begin;
        auto end=begin;
        while(end<nx && residual_.table(end,iy).nodes_[node].valid)++end;
        const auto count=end-begin;
        if(count>=4) {
          const auto key=std::pair{begin,end};
          auto f=factors.find(key);
          if(f==factors.end())f=factors.emplace(key,SplineFactor(
              std::span<const double>(residual_.x_).subspan(begin,count))).first;
          for(std::size_t k=0;k<9;++k) {
            for(std::size_t i=0;i<count;++i)values[i]=residual_.table(begin+i,iy).nodes_[node].d[k];
            f->second.slopes(std::span<const double>(values).first(count),
                std::span<double>(derivatives).first(count),std::span<double>(seconds).first(count));
            for(std::size_t i=0;i<count;++i) {
              if(!std::isfinite(derivatives[i]))throw std::runtime_error("nonfinite composition slope");
              auto& output=slopes_[(begin+i)*ny+iy]->nodes_[node];
              output.d[k]=derivatives[i];output.valid=true;
            }
          }
        }
        begin=end<nx?end+1:end;
      }
    }
  // Slope masks can be narrower than source masks near an isolated fragment.
  // Density inversion must see exactly the same contiguous support as eval.
  for(auto& p:slopes_)for(std::size_t it=0;it+1<p->t_.size();++it) {
    std::size_t hi=0;
    while(hi<p->q_.size() && p->nodes_[it*p->q_.size()+hi].valid &&
        p->nodes_[(it+1)*p->q_.size()+hi].valid)++hi;
    p->supported_hi_[it]=hi;
  }
}

SmoothMetalHelmholtzEos::WeightedTables
SmoothMetalHelmholtzEos::weights(const Composition& c,unsigned dx,unsigned dy) const {
  const auto q=residual_.coordinates(c);
  const double h=residual_.x_[q.x+1]-residual_.x_[q.x];
  const auto wx=hydrogen_weights(q.u,h,dx);
  const auto& y=residual_.y_;
  const double value=std::clamp(c.X[1],y.front(),y.back());
  if(dy>2)throw std::invalid_argument("unsupported composition derivative");
  WeightedTables result{};result.count=4*y.size();
  for(std::size_t j=0;j<y.size();++j) {
    double wy{};
    if(y.size()==3) {
      // Preserve the original three-plane arithmetic.
      const auto a=(j+1)%3,b=(j+2)%3;
      const double denominator=(y[j]-y[a])*(y[j]-y[b]);
      if(dy==0)wy=(value-y[a])*(value-y[b])/denominator;
      else if(dy==1)wy=(2*value-y[a]-y[b])/denominator;
      else wy=2/denominator;
    } else {
      // Four-node not-a-knot interpolation is a single cubic. Differentiate
      // its Lagrange products directly; this remains finite at each node.
      double p=1,first=0,second=0,denominator=1;
      for(std::size_t k=0;k<y.size();++k)if(k!=j) {
        const double factor=value-y[k];
        second=second*factor+2*first;first=first*factor+p;p*=factor;
        denominator*=y[j]-y[k];
      }
      wy=(dy==0?p:dy==1?first:second)/denominator;
    }
    for(std::size_t i=0;i<2;++i) {
      result.tables[j*4+i*2]={&residual_.table(q.x+i,j),wx[2*i]*wy};
      result.tables[j*4+i*2+1]={slopes_[(q.x+i)*y.size()+j].get(),wx[2*i+1]*wy};
    }
  }
  return result;
}

HelmholtzJet SmoothMetalHelmholtzEos::residual_jet(double T,double rho,const Composition& c,
    unsigned dx,unsigned dy) const {
  const auto w=weights(c,dx,dy);
  return HelmholtzTableEos::mixed_material_jet(T,rho,w.span());
}

std::optional<Eos::DensityRange> SmoothMetalHelmholtzEos::density_range(double T,const Composition& c) const {
  DensityRange result{0,std::numeric_limits<double>::infinity()};
  const auto tables=weights(c,0,0);
  for(const auto& w:tables.span()) {
    const auto range=w.table->material_density_range(T);
    result.min=std::max(result.min,range.min);result.max=std::min(result.max,range.max);
  }
  if(result.min>=result.max)throw std::domain_error("smooth EOS: empty source overlap");
  return result;
}

EosResponse SmoothMetalHelmholtzEos::eval_with_derivatives(double T,double rho,const Composition& c) const {
  auto f=residual_jet(T,rho,c,0,0);f[0][0]+=full_mixing(c);
  return helmholtz_response(T,rho,f);
}

EosCompositionResponse SmoothMetalHelmholtzEos::composition_response(double T,double rho,const Composition& c) const {
  EosCompositionResponse result{};
  for(unsigned k=0;k<2;++k) {
    const auto f=residual_jet(T,rho,c,k==0?1:0,k==1?1:0);
    result.dP[k]=rho*T*f[0][1];result.dE[k]=-T*f[1][0];
  }
  return result;
}

CompositionPotentialResponse SmoothMetalHelmholtzEos::composition_potential(double T,double rho,const Composition& c) const {
  const auto f=residual_jet(T,rho,c,0,0);
  if(c.X[0]<=0 || c.X[1]<=0 || c.X[2]<=0)
    throw std::domain_error("chemical derivatives require positive active H1, He3 and He4 populations");
  CompositionPotentialResponse result{};result.phi=f[0][0]+full_mixing(c);
  const std::array<double,3> n{c.X[0],c.X[1]/3,c.X[2]/4};
  constexpr double b[3][2]={{1,0},{0,1./3},{-.25,-.25}};
  for(unsigned k=0;k<2;++k) {
    const auto g=residual_jet(T,rho,c,k==0?1:0,k==1?1:0);
    result.gradient[k]=g[0][0];result.dgradient_dlnT[k]=g[1][0];result.dgradient_dlnRho[k]=g[0][1];
    for(unsigned i=0;i<3;++i)result.gradient[k]+=constants::R_gas*b[i][k]*(std::log(n[i])+1);
    for(unsigned l=k;l<2;++l) {
      const auto second=residual_jet(T,rho,c,(k==0?1:0)+(l==0?1:0),(k==1?1:0)+(l==1?1:0));
      double value=second[0][0];
      for(unsigned i=0;i<3;++i)value+=constants::R_gas*b[i][k]*b[i][l]/n[i];
      result.hessian[k][l]=result.hessian[l][k]=value;
    }
  }
  result.gradient[1]-=.5*constants::R_gas*std::log(nuclides[1].A/nuclides[2].A);
  return result;
}

CompositionPotentialResponse SmoothMetalHelmholtzEos::active_composition_potential(
    double T,double rho,const Composition& c,std::array<bool,2> active) const {
  if(active[0] && active[1])return composition_potential(T,rho,c);
  const auto f=residual_jet(T,rho,c,0,0);
  if((active[0] && c.X[0]<=0) || (active[1] && c.X[1]<=0) ||
      ((active[0] || active[1]) && c.X[2]<=0))
    throw std::domain_error("chemical derivatives require positive active H1, He3 and He4 populations");
  CompositionPotentialResponse result{};result.phi=f[0][0]+full_mixing(c);
  const double absent=std::numeric_limits<double>::quiet_NaN();
  result.gradient.fill(absent);result.dgradient_dlnT.fill(absent);
  result.dgradient_dlnRho.fill(absent);
  for(auto& row:result.hessian)row.fill(absent);
  const std::array<double,3> n{c.X[0],c.X[1]/3,c.X[2]/4};
  constexpr double b[3][2]={{1,0},{0,1./3},{-.25,-.25}};
  for(unsigned k=0;k<2;++k)if(active[k]) {
    const auto g=residual_jet(T,rho,c,k==0?1:0,k==1?1:0);
    result.gradient[k]=g[0][0];result.dgradient_dlnT[k]=g[1][0];result.dgradient_dlnRho[k]=g[0][1];
    // Absent, unselected ions contribute neither log(0) nor 0/0. Retain the
    // original arithmetic for all positive populations, including zero b.
    for(unsigned i=0;i<3;++i)if(n[i]>0)
      result.gradient[k]+=constants::R_gas*b[i][k]*(std::log(n[i])+1);
    for(unsigned l=k;l<2;++l)if(active[l]) {
      const auto second=residual_jet(T,rho,c,(k==0?1:0)+(l==0?1:0),(k==1?1:0)+(l==1?1:0));
      double value=second[0][0];
      for(unsigned i=0;i<3;++i)if(n[i]>0)value+=constants::R_gas*b[i][k]*b[i][l]/n[i];
      result.hessian[k][l]=result.hessian[l][k]=value;
    }
  }
  if(active[1])result.gradient[1]-=.5*constants::R_gas*std::log(nuclides[1].A/nuclides[2].A);
  return result;
}
} // namespace ember

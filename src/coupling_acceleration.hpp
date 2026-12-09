#pragma once
#include "ember/evolution.hpp"
#include "ember/cn_burning.hpp"
#include "ember/metal_microscopic_transport.hpp"
#include <algorithm>
#include <cmath>
#include <deque>
#include <stdexcept>
#include <vector>

namespace ember::detail {
struct CompositionUpdate {
  std::vector<Composition> composition;
  std::vector<SpeciesVector> total_rates;
  std::vector<MetalSpeciesVector> total_metal_rates;
};

// Acceleration of the structure/composition fixed-point iteration. Only
// intermediate guesses are changed; the caller verifies the original equations.
class CouplingAcceleration {
 public:
  void clear() {history.clear();}
  void update(const std::vector<Composition>& input,const MixingRegions& regions,
      const CompositionUpdate& previous,CompositionUpdate& next) {
    if(history_regions!=regions)history.clear();
    history_regions=regions;
    history.push_back({flatten(input),flatten(next.composition),next});
    while(history.size()>3)history.pop_front();
    if(accelerate(next))return;
    for(std::size_t i=0;i<input.size();++i)
      next.composition[i]=mean_composition(input[i],next.composition[i]);
    if(next.total_rates.size()!=previous.total_rates.size()
        || next.total_metal_rates.size()!=previous.total_metal_rates.size())
      throw std::logic_error("coupling history: incompatible heat rates");
    const auto damp=[&](auto member) {
      auto& a=next.*member;const auto& b=previous.*member;
      for(std::size_t i=0;i<a.size();++i)for(std::size_t k=0;k<a[i].size();++k)
        a[i][k]=.5*(a[i][k]+b[i][k]);
    };
    damp(&CompositionUpdate::total_rates);damp(&CompositionUpdate::total_metal_rates);
  }
 private:
  struct Pass {std::vector<double> x,g;CompositionUpdate out;};
  std::deque<Pass> history;
  MixingRegions history_regions;
  static void validate_composition(const Composition& c) {
    if(c.basis!=AbundanceBasis::baryon_mass || std::abs(c.sum()-1)>1e-10)
      throw std::invalid_argument("coupling guess must have normalized baryonic abundances");
    for(double x:c.X)if(!std::isfinite(x) || x<0)
      throw std::invalid_argument("coupling guess must have nonnegative finite abundances");
    if(c.cn_molality)(void)cn_physical_ledger(c,*c.cn_molality);
  }
  static std::vector<double> flatten(const std::vector<Composition>& c) {
    std::vector<double> v;v.reserve(c.size()*(NSPEC+3));
    for(const auto& x:c) {
      for(double a:x.X)v.push_back(a);
      if(x.cn_molality)for(std::size_t j=0;j<3;++j)v.push_back(mass_numbers[j+3]*(*x.cn_molality)[j]);
    }
    return v;
  }
  // Type-II Anderson: gamma = argmin |f_k - dF gamma|, x_{k+1} = G_k - dG gamma, applied
  // with the same weights for active compositions and total species rates.
  bool accelerate(CompositionUpdate& next) {
    const std::size_t m=history.size()-1;
    if(m==0)return false;
    const auto& last=history.back();const std::size_t n=last.x.size();
    std::vector<std::vector<double>> dF(m,std::vector<double>(n)),dG(m,std::vector<double>(n));
    for(std::size_t j=0;j<m;++j)for(std::size_t i=0;i<n;++i) {
      const auto& a=history[j];const auto& b=history[j+1];
      dF[j][i]=(b.g[i]-b.x[i])-(a.g[i]-a.x[i]);dG[j][i]=b.g[i]-a.g[i];
    }
    std::vector<double> A(m*m),gamma(m);double trace=0;
    for(std::size_t j=0;j<m;++j) {
      for(std::size_t k=0;k<m;++k){double sum=0;for(std::size_t i=0;i<n;++i)sum+=dF[j][i]*dF[k][i];A[j*m+k]=sum;}
      double sum=0;for(std::size_t i=0;i<n;++i)sum+=dF[j][i]*(last.g[i]-last.x[i]);gamma[j]=sum;trace+=A[j*m+j];
    }
    if(!(trace>0))return false;
    for(std::size_t j=0;j<m;++j)A[j*m+j]+=1e-12*trace;
    for(std::size_t c=0;c<m;++c) {
      std::size_t q=c;for(std::size_t r=c+1;r<m;++r)if(std::abs(A[r*m+c])>std::abs(A[q*m+c]))q=r;
      if(!(std::abs(A[q*m+c])>0))return false;
      if(q!=c){for(std::size_t k=0;k<m;++k)std::swap(A[c*m+k],A[q*m+k]);std::swap(gamma[c],gamma[q]);}
      for(std::size_t r=c+1;r<m;++r){const double f=A[r*m+c]/A[c*m+c];for(std::size_t k=c;k<m;++k)A[r*m+k]-=f*A[c*m+k];gamma[r]-=f*gamma[c];}
    }
    for(std::size_t c=m;c-->0;){for(std::size_t k=c+1;k<m;++k)gamma[c]-=A[c*m+k]*gamma[k];gamma[c]/=A[c*m+c];}
    for(double g:gamma)if(!std::isfinite(g) || std::abs(g)>10){return false;}
    auto mixed=next;std::size_t idx=0;double fraction=1;
    const auto limit=[&](double from,double to) {
      if(!std::isfinite(to))return false;
      if(from==0)return to==0;
      if(to<=0) {
        const double f=.9*from/(from-to);
        if(f<fraction){fraction=f;}
      }
      return true;
    };
    std::size_t cell=0;
    for(auto& c:mixed.composition) {
      bool passive_metals=c.Z()<1e-20;
      for(const auto& p:history)passive_metals=passive_metals && p.out.composition[cell].Z()<1e-20;
      double trace_correction=0;
      for(std::size_t j=0;j<NSPEC;++j,++idx) {
        double v=c.X[j];for(std::size_t q=0;q<m;++q)v-=gamma[q]*dG[q][idx];
        if(passive_metals && j>=3 && j<=7) {
          // Solver guess only: trace metals keep the unaccelerated output.
          // This prevents irrelevant trace overshoots limiting H/He. The
          // final species solve and its checks remain unchanged.
          trace_correction+=v-c.X[j];
          v=c.X[j];
        }
        if(!limit(c.X[j],v)){return false;}
        c.X[j]=v;
      }
      if(c.cn_molality)for(std::size_t j=0;j<3;++j,++idx) {
        double v=mass_numbers[j+3]*(*c.cn_molality)[j];for(std::size_t q=0;q<m;++q)v-=gamma[q]*dG[q][idx];
        if(passive_metals)v=mass_numbers[j+3]*(*c.cn_molality)[j];
        if(!limit(mass_numbers[j+3]*(*c.cn_molality)[j],v)){return false;}
        (*c.cn_molality)[j]=v/mass_numbers[j+3];
      }
      c.X[2]+=trace_correction;
      ++cell;
    }

    auto mix_rates=[&](auto member)->bool {
      auto& now=mixed.*member;
      for(std::size_t q=0;q<=m;++q)if((history[q].out.*member).size()!=now.size())return false;
      for(std::size_t i=0;i<now.size();++i)for(std::size_t k=0;k<now[i].size();++k)
        for(std::size_t q=0;q<m;++q)now[i][k]-=gamma[q]*((history[q+1].out.*member)[i][k]-(history[q].out.*member)[i][k]);
      return true;
    };
    if(!mix_rates(&CompositionUpdate::total_rates) || !mix_rates(&CompositionUpdate::total_metal_rates))return false;
    if(fraction<.01){return false;}
    // Stay on the line between the conservative output and its affine
    // prediction, with trace metals retained. Scale compositions and heat rates together.
    for(unsigned trial=0;trial<8;++trial,fraction*=.5) {
      auto candidate=mixed;
      for(std::size_t i=0;i<candidate.composition.size();++i) {
        auto& c=candidate.composition[i];const auto& a=next.composition[i];
        for(std::size_t k=0;k<NSPEC;++k)c.X[k]=std::lerp(a.X[k],c.X[k],fraction);
        if(c.cn_molality)for(std::size_t k=0;k<3;++k)(*c.cn_molality)[k]=std::lerp((*a.cn_molality)[k],(*c.cn_molality)[k],fraction);
      }
      const auto rates=[&](auto member) {
        auto& a=candidate.*member;const auto& b=next.*member;
        for(std::size_t i=0;i<a.size();++i)for(std::size_t k=0;k<a[i].size();++k)a[i][k]=std::lerp(b[i][k],a[i][k],fraction);
      };
      rates(&CompositionUpdate::total_rates);rates(&CompositionUpdate::total_metal_rates);
      try {for(const auto& c:candidate.composition)validate_composition(c);}
      catch(const std::exception&) {continue;}

      next=std::move(candidate);return true;
    }
    return false;

  }
};
} // namespace ember::detail

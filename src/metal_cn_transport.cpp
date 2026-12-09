#include <atomic>
#include <functional>
#include <tuple>
#include <cstdlib>
#include <cstdio>
#include "ember/metal_cn_transport.hpp"
#include "ember/constants.hpp"
#include "ember/metal_group_transport.hpp"
#include "metal_cn_source.hpp"
#include "flux_chain.hpp"
#include "parallel_evaluate.hpp"
#include <algorithm>
#include <cmath>
#include <sstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace ember {
namespace { std::atomic<std::size_t> derivative_refreshes{0}; }
std::size_t metal_species_derivative_refreshes(){return derivative_refreshes.load(std::memory_order_relaxed);}

namespace {
using V=MetalCNVector;using M=MetalCNMatrix;
using detail::independent_evaluations;
// Separate total-metal transport from redistribution among C, N and inert mass.
// This exact change of variables removes repeated large d(flux)/dZ columns
// before finite storage is added to the diffusion blocks.
V total_metal_coordinates(const V& x) {
  return {x[0],x[1],x[2]+x[3]+x[4]+x[5],x[2],x[3],x[4],x[6]};
}
V isotope_coordinates(const V& x) {
  return {x[0],x[1],x[3],x[4],x[5],x[2]-x[3]-x[4]-x[5],x[6]};
}
M total_metal_matrix(const M& a) {
  M columns{},result{};
  for(std::size_t i=0;i<METAL_CN_SIZE;++i)
    columns[i]={a[i][0],a[i][1],a[i][5],a[i][2]-a[i][5],a[i][3]-a[i][5],a[i][4]-a[i][5],a[i][6]};
  for(std::size_t j=0;j<METAL_CN_SIZE;++j) {
    V col{};for(std::size_t i=0;i<METAL_CN_SIZE;++i)col[i]=columns[i][j];
    col=total_metal_coordinates(col);
    for(std::size_t i=0;i<METAL_CN_SIZE;++i)result[i][j]=col[i];
  }
  return result;
}
std::vector<V> solve_metal_chain(std::span<const M> E,std::span<const M> A,
    std::span<const M> B,std::span<const V> b,std::span<const V> d,
    std::vector<V>* face_fluxes=nullptr) {
  auto matrices=[](std::span<const M> input) {
    std::vector<M> out;out.reserve(input.size());for(const auto& m:input)out.push_back(total_metal_matrix(m));return out;
  };
  auto vectors=[](std::span<const V> input) {
    std::vector<V> out;out.reserve(input.size());for(const auto& v:input)out.push_back(total_metal_coordinates(v));return out;
  };
  const auto e=matrices(E),a=matrices(A),bb=matrices(B);const auto rhs=vectors(b),offset=vectors(d);
  auto answer=detail::solve_flux_chain<METAL_CN_SIZE>(e,a,bb,rhs,offset,face_fluxes);
  for(auto& v:answer)v=isotope_coordinates(v);
  if(face_fluxes)for(auto& v:*face_fluxes)v=isotope_coordinates(v);
  return answer;
}

void check(const Composition& c,const Composition& reference) {
  if(!c.cn_molality || c.cn_mass_convention!=CNMassConvention::explicit_metal_mass
      || c.basis!=AbundanceBasis::baryon_mass || c.metal_inventory!=MetalInventory::gs98)
    throw std::domain_error("metal CN transport: explicit physical composition required");
  (void)cn_physical_ledger(c,*c.cn_molality);
  if(c.Z()>0 && reference.Z()>0) {
    // Normalized ratios lose relative precision when the stored metal slots
    // are subnormal. Allow only their absolute representation error; retain
    // the ordinary pattern check at all resolved abundances.
    const double rounding=8*std::numeric_limits<double>::denorm_min();
    const double tolerance=1e-12+rounding/c.Z()+rounding/reference.Z();
    for(std::size_t k=3;k<METAL_END;++k)
      if(std::abs(c.X[k]/c.Z()-reference.X[k]/reference.Z())>tolerance)
        throw std::domain_error("metal CN transport: material patterns differ");
  }
}
}
MetalCNVector metal_cn_abundances(const Composition& c) {
  check(c,c);const auto& y=*c.cn_molality;
  const double carbon12=12*y[0],carbon13=13*y[1],nitrogen14=14*y[2];
  return {c.X[0],c.X[1],carbon12,carbon13,nitrogen14,cn_inert_metal_fraction(c.Z(),y),c[Species::H2]};
}
Composition metal_cn_composition(const Composition& reference,const MetalCNVector& v) {
  check(reference,reference);double helium=1,roundoff=0;
  for(std::size_t k=0;k<v.size();++k) {
    const double x=v[k];
    if(!std::isfinite(x) || x<0) {
      std::ostringstream message;
      message<<std::setprecision(4)<<"metal CN transport: invalid independent fraction "
             <<k<<" = "<<x;
      throw std::domain_error(message.str());
    }
    // Sum 1 - X_i with compensation. Summing X_i first can round away
    // positive trace He4 before the final subtraction in a hydrogen envelope.
    const double next=helium-x;
    roundoff+=std::abs(helium)>=x?(helium-next)-x:(-x-next)+helium;
    helium=next;
  }
  helium+=roundoff;
  if(helium<0)throw std::domain_error("metal CN transport: negative reference helium");
  const double Z=v[2]+v[3]+v[4]+v[5];auto c=reference;
  c.X[0]=v[0];c.X[1]=v[1];c.X[2]=helium;c[Species::H2]=v[METAL_CN_D];
  const auto pattern=reference.Z()>0?reference:solar_scaled(0.,1.);
  for(std::size_t k=3;k<METAL_END;++k)c.X[k]=Z*(pattern.X[k]/pattern.Z());
  c.cn_molality=CNAbundances{v[2]/12,v[3]/13,v[4]/14};check(c,reference);return c;
}
MetalCNFaceResponse common_metal_cn_flux(const MetalSpeciesFaceResponse& flux,
    const Composition& left,const Composition& right,bool derivatives) {
  if(left[Species::H2]!=0 || right[Species::H2]!=0)
    throw std::domain_error("metal CN flux: microscopic initial-D transport requires an isotope-aware provider");
  const auto a=metal_cn_abundances(left),b=metal_cn_abundances(right);check(right,left);
  MetalCNFaceResponse out;
  for(std::size_t row=0;row<2;++row) {
    out.rate[row]=flux.rate[row];
    if(derivatives)for(std::size_t col=0;col<6;++col) {
      const auto material=col<2?col:2;
      out.dleft[row][col]=flux.dleft[row][material];out.dright[row][col]=flux.dright[row][material];
    }
  }
  const double Za=left.Z(),Zb=right.Z(),f=flux.rate[2];
  if(Za<=0 || Zb<=0) {
    if(Za==0 && Zb==0 && f==0)return out;
    throw std::domain_error("metal CN flux: positive endpoint metal groups required");
  }
  const double positive=std::max(f,0.),negative=std::min(f,0.);
  for(std::size_t row=2;row<6;++row) {
    const double qa=a[row]/Za,qb=b[row]/Zb,donor=f>0?qa:(f<0?qb:.5*(qa+qb));
    out.rate[row]=positive*qa+negative*qb;
    if(derivatives)for(std::size_t col=0;col<6;++col) {
      const auto material=col<2?col:2;
      out.dleft[row][col]=flux.dleft[2][material]*donor
        +positive*((row==col?1.:0.)-(col>=2?qa:0.))/Za;
      out.dright[row][col]=flux.dright[2][material]*donor
        +negative*((row==col?1.:0.)-(col>=2?qb:0.))/Zb;
    }
  }
  return out;
}

namespace detail {
template<class L> MetalStepResult<L::N> metal_step(const Model& thermal,const Model& previous,
    const PPCNNetwork& nuclear,const MixingRegions& regions,const L& layout,double dt,
    const SpeciesTransportOptions& options,std::span<const double> common_mixing_rates) {
  using V=std::array<double,L::N>;using M=std::array<V,L::N>;
  constexpr std::size_t SIZE=L::N,DI=L::D;
  if(thermal.m!=previous.m || thermal.comp.size()!=thermal.size() || previous.comp.size()!=thermal.size()
      || thermal.M!=previous.M || !std::isfinite(dt) || dt<=0
      || !std::isfinite(options.abundance_tolerance) || options.abundance_tolerance<=0
      || !std::isfinite(options.integrated_balance_tolerance) || options.integrated_balance_tolerance<0
      || !std::isfinite(options.integrated_binding_tolerance) || options.integrated_binding_tolerance<0
      || !options.evaluation_threads || options.evaluation_threads>64
      || !options.max_iterations || !options.max_backtracks || regions.empty())
    throw std::invalid_argument("CN diffusion: invalid model, flux, step or options");
  const double balance_tolerance=options.integrated_balance_tolerance>0?
      options.integrated_balance_tolerance:options.abundance_tolerance;
  const double balance_scale=options.abundance_tolerance/balance_tolerance;
  if(!std::isfinite(balance_scale) || balance_scale<=0)
    throw std::invalid_argument("CN diffusion: unrepresentable tolerance ratio");
  if(!common_mixing_rates.empty() && common_mixing_rates.size()+1!=thermal.size())
    throw std::invalid_argument("CN diffusion: common mixing size differs");
  for(double g:common_mixing_rates)if(!std::isfinite(g) || g<0)
    throw std::invalid_argument("CN diffusion: invalid common mixing coefficient");
  const bool linear_mixing=std::any_of(common_mixing_rates.begin(),common_mixing_rates.end(),[](double g){return g>0;});
  const auto weights=nodal_mass_weights(thermal);
  layout.check_previous();
  std::vector<V> old;std::vector<double> mass;std::vector<std::size_t> faces;std::size_t next=0;
  for(auto [begin,end]:regions) {
    if(begin!=next || end<=begin || end>thermal.size())throw std::invalid_argument("CN diffusion: invalid partition");
    next=end;const auto anchor=layout.state(begin);V v{};double w=0;
    for(std::size_t i=begin;i<end;++i) {
      w+=weights[i];const auto x=layout.state(i);
      for(std::size_t k=0;k<SIZE;++k)v[k]+=weights[i]*(x[k]-anchor[k]);
    }
    for(std::size_t k=0;k<SIZE;++k)v[k]=anchor[k]+v[k]/w;old.push_back(v);mass.push_back(w/thermal.M);
    if(end<thermal.size())faces.push_back(end-1);
  }
  if(next!=thermal.size())throw std::invalid_argument("CN diffusion: incomplete partition");
  double maximum_D=0;
  for(const auto& v:old)maximum_D=std::max(maximum_D,v[DI]);
  const Nuclear& light=maximum_D>0?static_cast<const Nuclear&>(nuclear.light()):nuclear.pp();
  const double dunit=maximum_D>0 && maximum_D<1e-100?maximum_D:1.;
  const double dtol=dunit!=1.?1e-10:std::min(options.abundance_tolerance,
      std::max(1e-10*maximum_D,16*std::numeric_limits<double>::denorm_min()));
  auto physical=[&](V v){v[DI]*=dunit;return v;};
  auto composition=[&](const V& v,std::size_t cell){
    auto c=layout.composition(physical(v));
    // These proportions are advanced separately after the accepted interval.
    // Reconstructing the solved species must retain each cell's proportions,
    // including when several cells share one set of mixed abundances.
    c.inert_group_shares=previous.comp[cell].inert_group_shares;
    return c;
  };
  auto measure=[&](const V& v) {
    double error=0;
    for(std::size_t k=0;k<SIZE;++k)
      error=std::max(error,k==DI?std::abs(v[k])/dtol*options.abundance_tolerance:std::abs(v[k]));
    return error;
  };
  for(auto& v:old)v[DI]/=dunit;
  const auto n=regions.size();auto current=old;
  if(options.initial_guess.empty()) {
    // Old regional abundances are a conservative starting iterate. The
    // implicit solve updates burning and all seven independent masses together.
  } else {
    if(options.initial_guess.size()!=thermal.size())throw std::invalid_argument("CN diffusion: guess size differs");
    for(std::size_t i=0;i<n;++i) {
      const auto anchor=layout.guess(regions[i].first);
      current[i]={};double weight=0;
      for(std::size_t cell=regions[i].first;cell<regions[i].second;++cell) {
        const auto v=layout.guess(cell);weight+=weights[cell];
        for(std::size_t k=0;k<SIZE;++k)current[i][k]+=weights[cell]*(v[k]-anchor[k]);
      }
      for(std::size_t k=0;k<SIZE;++k)current[i][k]=anchor[k]+current[i][k]/weight;
    }
    for(auto& v:current)v[DI]/=dunit;
  }
  if(options.seed_present_species) {
    V mean{};std::array<bool,SIZE> absent{};double weight=0;
    for(std::size_t i=0;i<n;++i) {
      weight+=mass[i];
      for(std::size_t k=0;k<SIZE;++k){mean[k]+=mass[i]*current[i][k];absent[k]|=current[i][k]==0;}
    }
    bool seed=false;
    for(std::size_t k=0;k<SIZE;++k){mean[k]/=weight;seed|=absent[k]&&mean[k]>0;}
    double fraction=.01;
    if(seed)for(const auto& v:current)for(std::size_t k=0;k<SIZE;++k)
      if(v[k]>0&&mean[k]>v[k])fraction=std::min(fraction,.01*(v[k]/(mean[k]-v[k])));
    // Mix complete compositions, including the implicit He4 remainder.
    // Adding only absent components can make their sum exceed one. This
    // changes the Newton guess; the conserved starting state stays intact.
    // Limit increases of present species to 1%, so the guess does not supply
    // substantial temporary fuel to a depleted, cold core.
    if(seed)for(auto& v:current)for(std::size_t k=0;k<SIZE;++k)
      v[k]=(1-fraction)*v[k]+fraction*mean[k];
  }
  struct Evaluation {
    std::vector<M> E,A,B;std::vector<V> residual,storage;std::vector<typename L::Face> faces;
    V balance{};double norm{};
  };
  const double factor=dt/thermal.M;
  auto evaluate=[&](const std::vector<V>& candidate,bool derivatives) {
    Evaluation out;out.E.resize(n);out.A.resize(n-1);out.B.resize(n-1);out.residual.resize(n);out.storage.resize(n);out.faces.resize(n-1);
    std::vector<Composition> compositions(n);
    independent_evaluations(n,options.evaluation_threads,[&](std::size_t i) {
      Composition c;
      try {c=composition(candidate[i],regions[i].first);check(c,layout.reference());}
      catch(const std::domain_error& e) {
        throw std::domain_error(std::string(e.what())+" at cell "+std::to_string(regions[i].first));
      }
      compositions[i]=c;
      for(std::size_t k=0;k<SIZE;++k){out.E[i][k][k]=mass[i];out.residual[i][k]=mass[i]*(candidate[i][k]-old[i][k]);}
      for(std::size_t cell=regions[i].first;cell<regions[i].second;++cell) {
        auto local=c;local.inert_group_shares=previous.comp[cell].inert_group_shares;
        const auto source=layout.source(thermal.T(cell),thermal.rho(cell),local,light,nuclear.cn());
        for(std::size_t row=0;row<SIZE;++row) {
          const double row_unit=row==DI?dunit:1.;
          // For trace D, lambda remains representable after lambda*XD has
          // underflowed. Its D-screening correction is below binary64
          // precision here; this is the same implicit destruction equation.
          const double rate=row==DI && dunit!=1.
              ?source.jacobian[row][row]*candidate[i][row]:source.source[row]/row_unit;
          out.residual[i][row]-=factor*weights[cell]*rate;
          if(derivatives)for(std::size_t col=0;col<SIZE;++col) {
            const double column_unit=col==DI?dunit:1.;
            const double jacobian=row==DI && col==DI
                ?source.jacobian[row][col]:source.jacobian[row][col]*column_unit/row_unit;
            out.E[i][row][col]-=factor*weights[cell]*jacobian;
          }
        }
      }
      out.storage[i]=out.residual[i];
    });
    for(std::size_t i=0;i<n;++i) {
      // Accumulate source/storage before adding fluxes: closed-end conservation
      // must not be hidden by cancellation of large opposing face terms.
      for(std::size_t k=0;k<SIZE;++k)out.balance[k]+=out.residual[i][k];
    }
    independent_evaluations(n-1,options.evaluation_threads,[&](std::size_t i) {
      auto left=compositions[i],right=compositions[i+1];
      left.inert_group_shares=previous.comp[faces[i]].inert_group_shares;
      right.inert_group_shares=previous.comp[faces[i]+1].inert_group_shares;
      auto& f=out.faces[i];f=layout.flux(faces[i],left,right,physical(candidate[i]),physical(candidate[i+1]),derivatives);
      f.rate[DI]/=dunit;
      if(derivatives)for(std::size_t row=0;row<SIZE;++row)for(std::size_t col=0;col<SIZE;++col) {
        if(row==DI && col==DI)continue;
        const double column_unit=col==DI?dunit:1.,row_unit=row==DI?dunit:1.;
        f.dleft[row][col]=f.dleft[row][col]*column_unit/row_unit;
        f.dright[row][col]=f.dright[row][col]*column_unit/row_unit;
      }
      detail::flux_finite(f.rate);
      if(derivatives){detail::flux_finite(f.dleft);detail::flux_finite(f.dright);}
    });
    for(std::size_t i=0;i+1<n;++i) {
      const auto& f=out.faces[i];
      const double g=linear_mixing?common_mixing_rates[faces[i]]:0.;
      for(std::size_t row=0;row<SIZE;++row) {
        const double rate=f.rate[row]+g*(candidate[i][row]-candidate[i+1][row]);
        out.residual[i][row]+=factor*rate;out.residual[i+1][row]-=factor*rate;
        if(derivatives)for(std::size_t col=0;col<SIZE;++col) {
          out.A[i][row][col]=factor*(f.dleft[row][col]+(row==col?g:0));
          out.B[i][row][col]=factor*(-f.dright[row][col]+(row==col?g:0));
        }
      }
    }
    for(std::size_t i=0;i<n;++i){detail::flux_finite(out.residual[i]);out.norm=std::max(out.norm,measure(out.residual[i])/mass[i]);}
    detail::flux_finite(out.balance);return out;
  };
  auto newton_correction=[&](const std::vector<V>& at,const Evaluation& value,const Evaluation& jacobian,
      std::vector<V>* conserved_flux=nullptr) {
    auto rhs=value.residual;std::vector<V> offset(n-1);
    if(!linear_mixing) {
      for(auto& row:rhs)for(double& x:row)x=-x;
      return layout.solve(jacobian.E,jacobian.A,jacobian.B,rhs,offset);
    }
    // Solve for the absolute next state. The linear mixing flux has exactly
    // zero affine offset; forming it by subtracting its large face residuals
    // would lose finite mass/reaction terms before block elimination begins.
    for(std::size_t i=0;i<n;++i) {
      rhs[i]=detail::flux_product(jacobian.E[i],at[i]);
      for(std::size_t k=0;k<SIZE;++k)rhs[i][k]-=value.storage[i][k];
    }
    for(std::size_t i=0;i+1<n;++i) {
      const auto left=detail::flux_product(jacobian.faces[i].dleft,at[i]);
      const auto right=detail::flux_product(jacobian.faces[i].dright,at[i+1]);
      for(std::size_t k=0;k<SIZE;++k)offset[i][k]=factor*(value.faces[i].rate[k]-left[k]-right[k]);
    }
    auto destination=layout.solve(jacobian.E,jacobian.A,jacobian.B,rhs,offset,conserved_flux);
    for(std::size_t i=0;i<n;++i)for(std::size_t k=0;k<SIZE;++k)destination[i][k]-=at[i][k];
    return destination;
  };
  // The species solve must conserve enough binding energy for a faint
  // cooling star, even when its local abundance correction is already small.
  // This changes the stopping test, never the fluxes or the solved equations.
  // Keep it out of the line-search merit: a roundoff-scale global budget must
  // not prevent the large local corrections needed early in a Newton solve.
  const auto binding_merit=[&](const std::vector<V>& candidate,const V& balance) {
    if(options.integrated_binding_tolerance==0)return 0.;
    const auto ulp=[](double x){return std::nextafter(x,std::numeric_limits<double>::infinity())-x;};
    long double error=0,roundoff=0;
    for(std::size_t k=0;k<SIZE;++k) {
      const double unit=k==DI?dunit:1.;
      const long double binding=layout.binding(k);
      error+=binding*balance[k]*unit;
      for(std::size_t i=0;i<n;++i)
        roundoff+=mass[i]*std::abs(binding)*2*(ulp(old[i][k]*unit)+ulp(candidate[i][k]*unit));
    }
    return options.abundance_tolerance*static_cast<double>(std::abs(error)
        /(options.integrated_binding_tolerance+roundoff));
  };
  // Bound the unsolved fraction of this interval's redistribution. An
  // absolute correction bound alone can accept the old state at every short
  // diffusion step, even though its accumulated change is significant.
  // Weight this relative test by region mass; the separate local maximum
  // still limits every cell's absolute correction.
  const auto increment_norm=[&](const std::vector<V>& difference) {
    double sum=0;
    for(std::size_t i=0;i<n;++i) {
      const double x=measure(difference[i]);sum+=(mass[i]/thermal.M)*x*x;
    }
    return std::sqrt(sum);
  };
  auto increment_tolerance=[&](const std::vector<V>& at) {
    double sum=0;
    for(std::size_t i=0;i<n;++i) {
      V difference{};for(std::size_t k=0;k<SIZE;++k)difference[k]=at[i][k]-old[i][k];
      const double x=measure(difference);sum+=(mass[i]/thermal.M)*x*x;
    }
    return std::min(options.abundance_tolerance,
        std::max(64*std::numeric_limits<double>::epsilon(),.01*std::sqrt(sum)));
  };
  MetalStepResult<SIZE> result;std::string last_rejection;
  double last_balance=0,last_binding=0,last_damping=0;bool refreshed=false;
  std::size_t correction_region=0,correction_component=0;
  for(std::size_t iteration=0;iteration<options.max_iterations;) {
    const auto state=evaluate(current,true);result.residual_history.push_back(state.norm);
    std::vector<V> conserved_flux;
    const auto correction=newton_correction(current,state,state,linear_mixing?&conserved_flux:nullptr);
    double change=0;
    for(std::size_t i=0;i<n;++i) {
      const auto& row=correction[i];const double local=measure(row);
      if(local>change) {
        change=local;correction_region=i;
        for(std::size_t k=0;k<SIZE;++k) {
          const double value=k==DI?std::abs(row[k])/dtol*options.abundance_tolerance:std::abs(row[k]);
          if(value==local){correction_component=k;break;}
        }
      }
    }
    result.residual=state.norm;result.abundance_correction=change;
    V balance_floor{};
    if(n==1 && options.single_region_balance_floor) {
      const auto ulp=[](double x){return std::nextafter(std::abs(x),std::numeric_limits<double>::infinity())-std::abs(x);};
      for(std::size_t k=0;k<SIZE;++k)balance_floor[k]=4*std::abs(state.E[0][k][k])*ulp(current[0][k]);
    }
    auto excess=[&](const V& b){V e{};for(std::size_t k=0;k<SIZE;++k)e[k]=std::max(0.,std::abs(b[k])-balance_floor[k]);return e;};
    const double merit=std::max(change,balance_scale*measure(excess(state.balance)));
    last_balance=measure(state.balance);last_binding=binding_merit(current,state.balance);
    const auto finish=[&]() {
      result.iterations=iteration;result.integrated_balance=physical(state.balance);result.composition=previous.comp;
      result.states.assign(thermal.size(),V{});
      for(std::size_t i=0;i<n;++i)for(std::size_t cell=regions[i].first;cell<regions[i].second;++cell) {
        result.composition[cell]=composition(current[i],cell);result.states[cell]=physical(current[i]);}
      for(std::size_t i=0;i+1<n;++i) {
        auto rate=state.faces[i].rate;
        // Return the flux of the converged linearized conservation solve.
        // Its constituent gradients can be smaller than a stored abundance
        // ULP. The independent reconstruction still checks every cell at
        // the original tolerance; no boundary or source is repaired there.
        if(linear_mixing)for(std::size_t k=0;k<SIZE;++k)rate[k]=conserved_flux[i][k]/factor;
        result.boundary_fluxes.push_back({faces[i],physical(rate)});
      }
    };
    if(increment_norm(correction)<=increment_tolerance(current) && merit<=options.abundance_tolerance && last_binding<=options.abundance_tolerance) {
      finish();return result;
    }
    // Same stop if the iteration budget ends on a positivity-limited crawl (trace He4 at the H/He
    // interface); the interval binding closure may be at most twice its tolerance here.
    if(iteration+1==options.max_iterations && options.stall_tolerance>0 && change<=options.stall_tolerance
        && increment_norm(correction)*std::sqrt(thermal.M)<=options.stall_increment_tolerance && last_binding<=2*options.abundance_tolerance) {
      std::fprintf(stderr,"species iteration-limit stop accepted: correction %.3e binding %.3e region %zu\n",
          change,last_binding,regions[correction_region].first);
      finish();return result;
    }
    auto direction=correction;
    if(change<=options.abundance_tolerance && last_binding>options.abundance_tolerance) {
      // Recover inventory precision in a locally converged Newton direction.
      // The original residuals and binding audit still accept the new state.
      std::vector<V> weight(n);V total{};
      for(std::size_t i=0;i<n;++i) {
        const double helium=composition(current[i],regions[i].first).X[2];
        for(std::size_t k=0;k<SIZE;++k) {
          weight[i][k]=std::max(0.,std::min(current[i][k],helium));
          total[k]+=mass[i]*weight[i][k];
        }
      }
      for(auto& w:weight)for(std::size_t k=0;k<SIZE;++k)w[k]=total[k]>0?w[k]/total[k]:0.;
      try{direction=detail::conserve_flux_inventory<SIZE>(state.E,weight,state.balance,correction);}
      catch(const std::domain_error&){direction=correction;}
    }
    bool accepted=false;double best_merit=merit,accepted_damping=0;std::vector<V> best;
    auto search=[&](const std::vector<V>& direction) {
      // Optional: start from four times the last accepted damping (capped at one) instead of always at one. The
      // acceptance test is unchanged; consistently short steps no longer pay for the rejected longer trials.
      double damping=options.adaptive_line_search&&last_damping>0?std::min(1.,4*last_damping):1.;std::vector<V> last;
      for(std::size_t trial=0;trial<options.max_backtracks;++trial,damping*=.5) {
        auto candidate=current;
        for(std::size_t i=0;i<n;++i) {
          for(std::size_t k=0;k<SIZE;++k)candidate[i][k]+=damping*direction[i][k];
          if(options.seed_present_species) {
            // Keep a roundoff-sized dependent He4 remainder representable in
            // trial arithmetic and face averages. The conservative equations,
            // previous state, merit and final inventory/binding audits are unchanged.
            const auto physical_candidate=physical(candidate[i]);
            long double remainder=1.;bool valid=true;std::size_t largest=0;
            for(std::size_t k=0;k<SIZE;++k) {
              valid=valid && physical_candidate[k]>=0 && std::isfinite(physical_candidate[k]);
              remainder-=physical_candidate[k];
              if(physical_candidate[k]>physical_candidate[largest])largest=k;
            }
            constexpr double margin=4*std::numeric_limits<double>::epsilon();
            if(valid && largest!=DI && remainder<margin && remainder>=-margin) {
              for(int shift=0;shift<16 && remainder<margin;++shift) {
                const double old_value=candidate[i][largest];
                candidate[i][largest]=std::nextafter(old_value,0.);
                remainder+=old_value-candidate[i][largest];
              }
            }
          }
        }
        if(candidate==current)break;if(candidate==last)continue;last=candidate;
        try {
          const auto test=evaluate(candidate,false);
          const auto remaining=newton_correction(candidate,test,state);
          double trial_change=0;for(const auto& row:remaining)trial_change=std::max(trial_change,measure(row));
          const double trial_merit=std::max(balance_scale*measure(excess(test.balance)),trial_change);
          if(trial_merit<merit*(1-1e-4*damping)
              || (trial_merit<=options.abundance_tolerance && increment_norm(remaining)<=increment_tolerance(candidate))) {
            if(!accepted || trial_merit<best_merit){best=std::move(candidate);best_merit=trial_merit;accepted_damping=damping;accepted=true;}
            break;
          }
        } catch(const std::domain_error& e){last_rejection=e.what();}
      }
    };
    // Try the positivity-limited direction first. A trace species can make
    // the ordinary Newton step inadmissible while other species need its
    // full correction. The final equations and acceptance bounds are unchanged.
    {
      auto limited=direction;bool changed=direction!=correction;
      for(std::size_t i=0;i<n;++i) {
        double positive=0,negative=0;
        for(std::size_t k=0;k<SIZE;++k) {
          if(limited[i][k]<-current[i][k]){limited[i][k]=-.9*current[i][k];changed=true;}
          const double step=limited[i][k]*(k==DI?dunit:1.);
          if(step>0)positive+=step;else negative+=step;
        }
        const auto c=composition(current[i],regions[i].first);const double helium=layout.helium4(c,physical(current[i]));
        if(positive+negative>helium && positive>0) {
          const double fraction=(.9*helium-negative)/positive;
          for(double& x:limited[i])if(x>0)x*=fraction;changed=true;
        }
      }
      if(changed)search(limited);
    }
    if(!accepted || accepted_damping<.125)search(direction);
    if(!accepted && direction!=correction)search(correction);
    if(!accepted && options.refresh_derivatives && !refreshed) {
      options.refresh_derivatives();refreshed=true;derivative_refreshes.fetch_add(1,std::memory_order_relaxed);
      continue; // Repeat this iteration from the same iterate with fresh derivatives.
    }
    // The phase kink in mu(X) can leave Newton cycling across a local crossing. Stop there only
    // if the leftover correction is small in the mass-weighted norm and the interval's
    // integrated binding energy still closes. Flux conservation remains exact.
    if(!accepted && options.stall_tolerance>0 && change<=options.stall_tolerance
        && increment_norm(correction)*std::sqrt(thermal.M)<=options.stall_increment_tolerance && last_binding<=options.abundance_tolerance) {
      std::fprintf(stderr,"species stall accepted: iteration %zu correction %.3e weighted %.3e region %zu\n",
          iteration,change,increment_norm(correction)*std::sqrt(thermal.M),regions[correction_region].first);
      finish();return result;
    }
    if(!accepted) {
      std::ostringstream error;error<<std::setprecision(4)<<"CN diffusion: line search failed at iteration "<<iteration
        <<", correction "<<change<<", weighted "<<increment_norm(correction)<<", binding "<<last_binding<<", region ["<<regions[correction_region].first<<','
        <<regions[correction_region].second<<"), component "<<correction_component
        <<", balance "<<measure(state.balance)<<", last rejection "<<last_rejection;
      throw std::runtime_error(error.str());
    }
    if(std::getenv("EMBER_SPECIES_TRACE")) {
      std::fprintf(stderr,"species it %zu change %.3e region %zu comp %zu merit %.3e -> %.3e damp %.3e binding %.3e\n",iteration,change,regions[correction_region].first,correction_component,merit,best_merit,accepted_damping,last_binding);
      if(iteration+2>=options.max_iterations)for(std::size_t i=0;i<n;++i)if(regions[i].first>=400&&regions[i].first<=412) {
        std::fprintf(stderr," cell %zu x",regions[i].first);for(std::size_t k=0;k<SIZE;++k)std::fprintf(stderr," %.6e",current[i][k]);
        std::fprintf(stderr," dx");for(std::size_t k=0;k<SIZE;++k)std::fprintf(stderr," %.2e",correction[i][k]);
        if(i+1<n){std::fprintf(stderr," rate");for(std::size_t k=0;k<SIZE;++k)std::fprintf(stderr," %.3e",state.faces[i].rate[k]);}
        std::fprintf(stderr,"\n");
      }
    }
    last_damping=accepted_damping;current=std::move(best);refreshed=false;++iteration;
  }
  std::ostringstream error;error<<std::setprecision(4)
    <<"CN diffusion: iteration limit (metal network; correction="<<result.abundance_correction
    <<", region=["<<regions[correction_region].first<<','<<regions[correction_region].second
    <<"), component="<<correction_component
    <<", local tolerance="<<options.abundance_tolerance<<", balance="<<last_balance
    <<", balance tolerance="<<balance_tolerance<<", binding merit="<<last_binding
    <<", damping="<<last_damping<<", last rejection="<<last_rejection<<')';
  throw std::runtime_error(error.str());
}
} // namespace detail

namespace {
// Production layout: H1, He3, C12, C13, N14, inert metal mass, initial D (one common metal velocity).
struct CommonLayout {
  static constexpr std::size_t N=METAL_CN_SIZE,D=METAL_CN_D;
  using Face=MetalCNFaceResponse;
  const Model& previous;const MetalCNFlux& provider;std::span<const Composition> guesses;
  const Composition& reference()const{return previous.comp.front();}
  void check_previous()const{for(const auto& c:previous.comp)check(c,reference());for(const auto& c:guesses)check(c,reference());}
  MetalCNVector state(std::size_t cell)const{return metal_cn_abundances(previous.comp[cell]);}
  MetalCNVector guess(std::size_t cell)const{return metal_cn_abundances(guesses[cell]);}
  Composition composition(const MetalCNVector& v)const{return metal_cn_composition(reference(),v);}
  // Block chain solve in total-metal coordinates (as production).
  std::vector<MetalCNVector> solve(std::span<const std::array<MetalCNVector,N>> E,std::span<const std::array<MetalCNVector,N>> A,
      std::span<const std::array<MetalCNVector,N>> B,std::span<const MetalCNVector> b,std::span<const MetalCNVector> d,
      std::vector<MetalCNVector>* face_fluxes=nullptr)const{return solve_metal_chain(E,A,B,b,d,face_fluxes);}
  // Binding energy per unit mass fraction relative to He4 (H1, He3, C12, C13, N14, inert metals, D).
  double binding(std::size_t k)const{
    constexpr std::array<std::size_t,METAL_CN_SIZE> slot{0,1,3,4,5,7,8};
    return (nuclides[slot[k]].A/mass_numbers[slot[k]]-nuclides[2].A/4)*constants::c*constants::c;}
  detail::MetalCNSource source(double T,double rho,const Composition& c,const Nuclear& light,const CNNetwork& cn)const{
    return detail::metal_cn_source(T,rho,c,light,cn);}
  double helium4(const Composition& c,const MetalCNVector&)const{return cn_physical_ledger(c,*c.cn_molality).helium4;}
  Face flux_eval(std::size_t face,const Composition& a,const Composition& b,bool d)const{return provider(face,a,b,d);}
  Face flux(std::size_t face,const Composition& a,const Composition& b,const MetalCNVector&,const MetalCNVector&,bool d)const{
    return flux_eval(face,a,b,d);}
};
}
MetalCNTransportResult burn_metal_cn_and_diffuse(const Model& thermal,const Model& previous,
    const PPCNNetwork& nuclear,const MixingRegions& regions,const MetalCNFlux& flux,double dt,
    const SpeciesTransportOptions& options,std::span<const double> common_mixing_rates) {
  if(!flux)throw std::invalid_argument("CN diffusion: invalid model, flux, step or options");
  const CommonLayout layout{previous,flux,options.initial_guess};
  auto r=detail::metal_step(thermal,previous,nuclear,regions,layout,dt,options,common_mixing_rates);
  MetalCNTransportResult out;out.composition=std::move(r.composition);out.integrated_balance=r.integrated_balance;
  out.residual=r.residual;out.abundance_correction=r.abundance_correction;out.iterations=r.iterations;
  out.residual_history=std::move(r.residual_history);
  for(const auto& [face,rate]:r.boundary_fluxes)out.boundary_fluxes.push_back({face,rate});
  return out;
}

namespace {
GroupVector to_group(const MetalCNVector& v,std::span<const double> inert){
  GroupVector g{};for(std::size_t k=0;k<5;++k)g[k]=v[k];g[GROUP_D]=v[METAL_CN_D];
  for(std::size_t a=0;a<inert.size();++a)g[GROUP_INERT+a]=v[5]*inert[a];return g;}
MetalCNVector to_common(const GroupVector& g){
  MetalCNVector v{};for(std::size_t k=0;k<5;++k)v[k]=g[k];v[METAL_CN_D]=g[GROUP_D];
  for(std::size_t a=0;a<GROUP_MAX_INERT;++a)v[5]+=g[GROUP_INERT+a];return v;}
// Group layout for the shared implicit step. Inert groups have no nuclear source; their Jacobian columns are the
// production inert-metal column (metal mass added with the material pattern).
struct GroupLayout {
  static constexpr std::size_t N=GROUP_N,D=GROUP_D;
  using Face=GroupFaceResponse;
  const Model& previous;std::span<const GroupVector> states,guesses;const GroupFlux& provider;
  const Composition& reference()const{return previous.comp.front();}
  void check_previous()const{
    if(states.size()!=previous.size() || (!guesses.empty() && guesses.size()!=previous.size()))
      throw std::invalid_argument("metal groups: state size differs from the model");
    for(std::size_t i=0;i<states.size();++i){check(previous.comp[i],reference());check_group_state(previous.comp[i],states[i],GROUP_MAX_INERT);}
  }
  GroupVector state(std::size_t cell)const{return states[cell];}
  GroupVector guess(std::size_t cell)const{return guesses[cell];}
  Composition composition(const GroupVector& v)const{return group_composition(reference(),v);}
  // Generic block chain solve (stage-2 behaviour; group coordinates are not transformed).
  std::vector<GroupVector> solve(std::span<const std::array<GroupVector,N>> E,std::span<const std::array<GroupVector,N>> A,
      std::span<const std::array<GroupVector,N>> B,std::span<const GroupVector> b,std::span<const GroupVector> d,
      std::vector<GroupVector>* face_fluxes=nullptr)const{return detail::solve_flux_chain<N>(E,A,B,b,d,face_fluxes);}
  // As the production layout; every inert group carries the production inert-metal value (its Jacobian column too).
  double binding(std::size_t k)const{
    constexpr std::array<std::size_t,METAL_CN_SIZE> slot{0,1,3,4,5,7,8};
    const std::size_t c=k<5?k:(k==GROUP_D?std::size_t(METAL_CN_D):std::size_t(5));
    return (nuclides[slot[c]].A/mass_numbers[slot[c]]-nuclides[2].A/4)*constants::c*constants::c;}
  struct Source{GroupVector source{};GroupMatrix jacobian{};};
  Source source(double T,double rho,const Composition& c,const Nuclear& light,const CNNetwork& cn)const{
    const auto s=detail::metal_cn_source(T,rho,c,light,cn);Source out;
    auto map=[](std::size_t k)->std::ptrdiff_t{return k<5?std::ptrdiff_t(k):(k==METAL_CN_D?std::ptrdiff_t(GROUP_D):-1);};
    for(std::size_t row=0;row<METAL_CN_SIZE;++row){const auto r=map(row);if(r<0)continue;out.source[r]=s.source[row];
      for(std::size_t col=0;col<METAL_CN_SIZE;++col){
        if(col==5){for(std::size_t a=0;a<GROUP_MAX_INERT;++a)out.jacobian[r][GROUP_INERT+a]=s.jacobian[row][5];continue;}
        const auto q=map(col);if(q>=0)out.jacobian[r][q]=s.jacobian[row][col];}}
    return out;
  }
  double helium4(const Composition& c,const GroupVector&)const{return cn_physical_ledger(c,*c.cn_molality).helium4;}
  Face flux(std::size_t face,const Composition& a,const Composition& b,const GroupVector& va,const GroupVector& vb,bool d)const{
    return provider(face,a,b,va,vb,d);}
};
}
GroupVector group_state(const Composition& c,std::span<const double> inert){
  if(inert.size()>GROUP_MAX_INERT)throw std::invalid_argument("metal groups: too many inert groups");
  double sum=0;for(double f:inert){if(!(f>=0))throw std::invalid_argument("metal groups: negative inert fraction");sum+=f;}
  if(std::abs(sum-1)>1e-12)throw std::invalid_argument("metal groups: inert fractions must sum to one");
  return to_group(metal_cn_abundances(c),inert);
}
Composition group_composition(const Composition& reference,const GroupVector& g){
  for(double x:g)if(!std::isfinite(x)||x<0)throw std::domain_error("metal groups: invalid independent fraction");
  auto c=metal_cn_composition(reference,to_common(g));check_group_state(c,g,GROUP_MAX_INERT);return c;
}
void check_group_state(const Composition& c,const GroupVector& g,std::size_t inert_groups){
  if(inert_groups>GROUP_MAX_INERT)throw std::invalid_argument("metal groups: too many inert groups");
  for(double x:g)if(!std::isfinite(x)||x<0)throw std::domain_error("metal groups: invalid group fraction");
  const auto v=metal_cn_abundances(c),w=to_common(g);
  // H, He3 and D are copied exactly; metal entries agree to roundoff of the pattern sum Z.
  const double metal_tol=1e-13*std::max(c.Z(),1e-300);
  for(std::size_t k=0;k<METAL_CN_SIZE;++k){
    const double tol=(k>=2&&k<=5)?metal_tol:1e-15*std::max(std::abs(v[k]),1e-300);
    if(std::abs(v[k]-w[k])>tol)throw std::domain_error("metal groups: group state and composition/ledger disagree");}
  for(std::size_t a=inert_groups;a<GROUP_MAX_INERT;++a)if(g[GROUP_INERT+a]!=0)
    throw std::domain_error("metal groups: inactive inert group carries mass");
}
MetalGroupTransportResult burn_metal_groups_and_diffuse(const Model& thermal,const Model& previous,
    std::span<const GroupVector> states,const PPCNNetwork& nuclear,const MixingRegions& regions,const GroupFlux& flux,
    double dt,const SpeciesTransportOptions& options,std::span<const double> mixing,std::span<const GroupVector> guess){
  if(!flux)throw std::invalid_argument("metal groups: missing face flux");
  if(!options.initial_guess.empty())throw std::invalid_argument("metal groups: pass the group-state guess explicitly");
  const GroupLayout layout{previous,states,guess,flux};
  auto r=detail::metal_step(thermal,previous,nuclear,regions,layout,dt,options,mixing);
  MetalGroupTransportResult out;out.composition=std::move(r.composition);out.states=std::move(r.states);
  out.boundary_fluxes=std::move(r.boundary_fluxes);out.integrated_balance=r.integrated_balance;
  out.residual=r.residual;out.abundance_correction=r.abundance_correction;out.iterations=r.iterations;
  return out;
}
GroupFaceResponse common_group_flux(const MetalSpeciesFaceResponse& flux,const GroupVector& a,const GroupVector& b,bool derivatives){
  if(a[GROUP_D]!=0 || b[GROUP_D]!=0)throw std::domain_error("metal group flux: initial-D transport requires an isotope-aware provider");
  GroupFaceResponse out;
  for(std::size_t row=0;row<2;++row){out.rate[row]=flux.rate[row];
    if(derivatives)for(std::size_t col=0;col<GROUP_D;++col){const auto material=col<2?col:2;
      out.dleft[row][col]=flux.dleft[row][material];out.dright[row][col]=flux.dright[row][material];}}
  double Za=0,Zb=0;for(std::size_t k=2;k<GROUP_D;++k){Za+=a[k];Zb+=b[k];}
  const double f=flux.rate[2];
  if(Za<=0 || Zb<=0){if(Za==0 && Zb==0 && f==0)return out;throw std::domain_error("metal group flux: positive endpoint metal groups required");}
  const double positive=std::max(f,0.),negative=std::min(f,0.);
  for(std::size_t row=2;row<GROUP_D;++row){
    const double qa=a[row]/Za,qb=b[row]/Zb,donor=f>0?qa:(f<0?qb:.5*(qa+qb));
    out.rate[row]=positive*qa+negative*qb;
    if(derivatives)for(std::size_t col=0;col<GROUP_D;++col){const auto material=col<2?col:2;
      out.dleft[row][col]=flux.dleft[2][material]*donor+positive*((row==col?1.:0.)-(col>=2?qa:0.))/Za;
      out.dright[row][col]=flux.dright[2][material]*donor+negative*((row==col?1.:0.)-(col>=2?qb:0.))/Zb;}
  }
  return out;
}

std::vector<Composition> burn_metal_cn_and_transport(const Model& thermal,const Model& previous,
    const PPCNNetwork& nuclear,const MixingRegions& regions,std::span<const double> diffusivity,
    double dt,double tolerance) {
  if(!diffusivity.empty() && diffusivity.size()+1!=thermal.size())
    throw std::invalid_argument("metal CN mixing: diffusivity dimensions differ");
  std::vector<double> rates(diffusivity.size());
  for(std::size_t i=0;i<rates.size();++i) {
    if(!std::isfinite(diffusivity[i]) || diffusivity[i]<0)
      throw std::invalid_argument("metal CN mixing: invalid diffusivity");
    const double r=.5*(thermal.r(i)+thermal.r(i+1)),rho=.5*(thermal.rho(i)+thermal.rho(i+1));
    const double area=4*std::acos(-1.)*r*r*rho;
    rates[i]=area*area*diffusivity[i]/(thermal.m[i+1]-thermal.m[i]);
  }
  const MetalCNFlux no_drift=[](std::size_t,const Composition&,const Composition&,bool) {
    return MetalCNFaceResponse{};
  };
  SpeciesTransportOptions options;options.abundance_tolerance=tolerance;
  return burn_metal_cn_and_diffuse(thermal,previous,nuclear,regions,no_drift,dt,options,rates).composition;
}

MetalFluxReconstruction reconstruct_metal_fluxes(const Model& current,
    const Model& previous,const PPCNNetwork& nuclear,const MixingRegions& regions,
    std::span<const MetalCNBoundaryFlux> boundaries,double dt,std::size_t threads) {
  if(current.m!=previous.m || current.size()!=previous.size()
      || current.comp.size()!=current.size() || previous.comp.size()!=previous.size()
      || current.M!=previous.M || !(current.M>0) || !std::isfinite(current.M)
      || !(dt>0) || !std::isfinite(dt) || regions.empty()
      || boundaries.size()!=regions.size()-1)
    throw std::invalid_argument("species reconstruction: invalid models, regions, boundaries or time");
  for(const auto* model:{&current,&previous})for(const auto& c:model->comp)
    if(c[Species::H2]!=0)
      throw std::invalid_argument("metal heat reconstruction: initial D needs an isotope-aware heat provider");
  using R=MetalSpeciesVector;
  auto collapsed=[](const MetalCNVector& x)->R{return {x[0],x[1],x[2]+x[3]+x[4]+x[5]};};
  auto abundance=[](const Composition& c,std::size_t k){return k<2?c.X[k]:c.Z();};
  const auto weights=nodal_mass_weights(current);
  for(const auto& c:current.comp)check(c,previous.comp.front());
  for(const auto& c:previous.comp)check(c,previous.comp.front());
  std::size_t next=0;
  for(std::size_t r=0;r<regions.size();++r) {
    const auto [begin,end]=regions[r];
    if(begin!=next || end<=begin || end>current.size())
      throw std::invalid_argument("species reconstruction: invalid region partition");
    next=end;
    for(std::size_t i=begin+1;i<end;++i)
      if(!current.comp[i].same_bulk_composition(current.comp[begin]))
        throw std::invalid_argument("species reconstruction: nonuniform new mixed region");
    if(r+1<regions.size()) {
      if(boundaries[r].face!=end-1)
        throw std::invalid_argument("species reconstruction: boundary index differs from partition");
      detail::flux_finite(boundaries[r].rate);
    }
  }
  if(next!=current.size())throw std::invalid_argument("species reconstruction: incomplete region partition");
  MetalFluxReconstruction result;
  result.face_rates.resize(current.size()-1);result.cell_balances.resize(current.size());
  result.region_balances.resize(regions.size());
  std::vector<std::array<long double,3>> change(current.size());
  std::array<long double,3> integrated{};
  const long double factor=static_cast<long double>(dt)/current.M;
  // Cell sources are independent; the ordered accumulation below is serial.
  std::vector<NuclearState> sources(current.size());
  detail::independent_evaluations(current.size(),threads,[&](std::size_t i) {
    sources[i]=nuclear.eval(current.T(i),current.rho(i),current.comp[i]);
  });
  for(std::size_t r=0;r<regions.size();++r) {
    const auto [begin,end]=regions[r];
    const R left=r?collapsed(boundaries[r-1].rate):R{};
    const R right=r+1<regions.size()?collapsed(boundaries[r].rate):R{};
    std::array<long double,3> accumulated{};
    for(std::size_t i=begin;i<end;++i) {
      NuclearResponse reaction;reaction.state=sources[i];
      detail::flux_finite(reaction.state.dXdt);
      double metal_source=0;for(std::size_t j=3;j<METAL_END;++j)metal_source+=reaction.state.dXdt[j];
      for(std::size_t k=0;k<3;++k) {
        change[i][k]=(static_cast<long double>(weights[i])/current.M)*
          ((static_cast<long double>(abundance(current.comp[i],k))-abundance(previous.comp[i],k))
           -static_cast<long double>(dt)*(k<2?reaction.state.dXdt[k]:metal_source));
        accumulated[k]+=change[i][k];integrated[k]+=change[i][k];
        if(i+1<end)result.face_rates[i][k]=static_cast<double>(left[k]-accumulated[k]/factor);
      }
      if(i+1<end)detail::flux_finite(result.face_rates[i]);
    }
    if(end<current.size())result.face_rates[end-1]=right;
    for(std::size_t k=0;k<3;++k)
      result.region_balances[r][k]=static_cast<double>(accumulated[k]+factor*(right[k]-left[k]));
    detail::flux_finite(result.region_balances[r]);
  }
  for(std::size_t i=0;i<current.size();++i) {
    const R left=i?result.face_rates[i-1]:R{};
    const R right=i+1<current.size()?result.face_rates[i]:R{};
    for(std::size_t k=0;k<3;++k)
      result.cell_balances[i][k]=static_cast<double>(change[i][k]+factor*
        (static_cast<long double>(right[k])-left[k]));
    detail::flux_finite(result.cell_balances[i]);
  }
  for(std::size_t k=0;k<3;++k)result.integrated_balance[k]=static_cast<double>(integrated[k]);
  detail::flux_finite(result.integrated_balance);return result;
}

} // namespace ember

namespace ember {
RegionHomogenization homogenize_region(Model& m,std::size_t begin,std::size_t end,
    std::vector<std::array<double,4>>* fractions,bool composition_shares,
    const std::function<double(double,double,const Composition&)>& energy) {
  if(!(begin<end && end<=m.size()) || (fractions && fractions->size()!=m.size()))
    throw std::invalid_argument("homogenize_region: invalid cell range or share field");
  RegionHomogenization out;if(end-begin<2)return out;
  const auto w=nodal_mass_weights(m);MetalCNVector mean{};double W=0,WI=0;std::array<double,4> shares{};
  for(std::size_t i=begin;i<end;++i) {
    const auto v=metal_cn_abundances(m.comp[i]);W+=w[i];WI+=w[i]*v[5];
    for(std::size_t k=0;k<v.size();++k)mean[k]+=w[i]*v[k];
    if(fractions)for(std::size_t k=0;k<4;++k)shares[k]+=w[i]*v[5]*(*fractions)[i][k];
  }
  for(double& x:mean)x/=W;
  out.zero_inert=!(WI>0);
  if(fractions){if(out.zero_inert)shares=(*fractions)[begin];else for(double& x:shares)x/=WI;}
  auto common=metal_cn_composition(m.comp[begin],mean);
  if(fractions && composition_shares)common.inert_group_shares=shares;
  for(std::size_t i=begin;i<end;++i) {
    const auto before=metal_cn_abundances(m.comp[i]);
    for(std::size_t k=0;k<before.size();++k)out.maximum_abundance_change=std::max(out.maximum_abundance_change,std::abs(before[k]-mean[k]));
    if(energy)out.energy_change_erg+=w[i]*(energy(m.T(i),m.rho(i),common)-energy(m.T(i),m.rho(i),m.comp[i]));
    m.comp[i]=common;if(fractions)(*fractions)[i]=shares;
  }
  out.mass_fraction=W/m.M;return out;
}
InstantaneousRegionRepair homogenize_nonuniform_regions(Model& model,
    const std::function<MixingRegions(const Model&)>& partition,std::vector<std::array<double,4>>* group_fractions,
    bool composition_shares,const std::function<double(double,double,const Composition&)>& energy,
    double maximum_mass_fraction,double maximum_abundance_change,std::size_t maximum_passes,bool include_group_shares) {
  if(!(maximum_mass_fraction>0 && std::isfinite(maximum_mass_fraction))
      || !(maximum_abundance_change>0 && std::isfinite(maximum_abundance_change)) || maximum_passes==0 || !partition)
    throw std::invalid_argument("homogenize_nonuniform_regions: invalid bounds");
  Model trial=model;std::vector<std::array<double,4>> fractions;
  if(group_fractions)fractions=*group_fractions;
  const auto weights=nodal_mass_weights(model);
  const auto same=[&](const Composition& a,const Composition& b) {
    return include_group_shares?a==b:a.same_bulk_composition(b);
  };
  std::vector<char> touched(model.size(),0);
  InstantaneousRegionRepair out;bool stable=false;
  for(std::size_t pass=0;pass<maximum_passes && !stable;++pass) {
    stable=true;
    for(auto [begin,end]:partition(trial)) {
      if(end-begin<2)continue;
      bool uniform=true;
      for(std::size_t i=begin+1;i<end && uniform;++i)uniform=same(trial.comp[i],trial.comp[begin]);
      if(uniform)continue;
      // Averaging can destabilize an adjacent face previously stabilized by a composition gradient.
      // Join newly exposed regions to the cells already mixed. This is a bounded instantaneous
      // approximation, not a calculation of the semiconvective mixing rate.
      while(begin>0 && touched[begin-1])--begin;
      while(end<trial.size() && touched[end])++end;
      const auto r=homogenize_region(trial,begin,end,group_fractions?&fractions:nullptr,composition_shares,energy);
      out.maximum_abundance_change=std::max(out.maximum_abundance_change,r.maximum_abundance_change);
      out.energy_change_erg+=r.energy_change_erg;++out.regions;stable=false;
      for(std::size_t i=begin;i<end;++i)touched[i]=1;
    }
    out.passes=pass+1;
  }
  if(!stable) { // the last pass changed something: its resulting partition should already be uniform
    // v2 (solar-grid-v2-dec07): a partition that still flips after every pass is kept as mixed so far,
    // with a notice, instead of stopping the star. The next step mixes whatever remains convective.
    bool uniform=true;
    for(const auto [begin,end]:partition(trial))for(std::size_t i=begin+1;i<end && uniform;++i)
      uniform=same(trial.comp[i],trial.comp[begin]);
    if(!uniform) {
      std::fprintf(stderr,"v2: instantaneous-region mixing did not settle after %zu passes; model left unmixed\n",out.passes);
      InstantaneousRegionRepair none;none.passes=out.passes;return none;
    }
  }
  long double mass=0;
  for(std::size_t i=0;i<model.size();++i)if(touched[i]) {
    out.touched_cells.push_back(i);
    mass+=weights[i];
    // A succession of small changes can exceed the bound cumulatively.
    const auto before=metal_cn_abundances(model.comp[i]),after=metal_cn_abundances(trial.comp[i]);
    for(std::size_t k=0;k<before.size();++k)
      out.maximum_abundance_change=std::max(out.maximum_abundance_change,std::abs(after[k]-before[k]));
    for(std::size_t k=0;k<model.comp[i].X.size();++k)
      out.maximum_abundance_change=std::max(out.maximum_abundance_change,std::abs(trial.comp[i].X[k]-model.comp[i].X[k]));
    if(group_fractions)for(std::size_t k=0;k<4;++k)
      out.maximum_abundance_change=std::max(out.maximum_abundance_change,
          std::abs(after[5]*fractions[i][k]-before[5]*(*group_fractions)[i][k]));
  }
  out.mass_fraction=static_cast<double>(mass/model.M);
  if(out.mass_fraction>maximum_mass_fraction || out.maximum_abundance_change>maximum_abundance_change) {
    // v2: an over-bound repair is skipped with a notice instead of stopping the star.
    std::fprintf(stderr,"v2: instantaneous-region mixing over bounds (mass fraction %.4g, abundance change %.4g); model left unmixed\n",
      out.mass_fraction,out.maximum_abundance_change);
    InstantaneousRegionRepair none;none.passes=out.passes;return none;
  }
  model=std::move(trial);if(group_fractions)*group_fractions=std::move(fractions);
  return out;
}
} // namespace ember

#include "ember/collision_transport.hpp"
#include "ember/gs98_mixture.hpp"
#include "ember/detail/differential.hpp"
#include <type_traits>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <numbers>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace ember {
namespace {
constexpr double kb=1.380649e-16, mu=1.66053906660e-24;
constexpr double me=9.1093837015e-28, hbar=1.054571817e-27;
constexpr double e2=2.3070775523417355e-19, pi=std::numbers::pi;
void require(bool ok,const char* why) {
  if(!ok) throw std::domain_error(std::string("collision transport: ")+why);
}
// A fixed quadrature in energy minus chemical potential. At eta >= 128,
// occupation derivatives are exponentially small outside [-80,80].
// The central panel resolves the Fermi surface; the tails retain high modes.
struct FermiRule {std::vector<double> x,w;};
const FermiRule& fermi_rule() {
  static const FermiRule result=[] {
    FermiRule r;
    for(const auto panel:std::array<std::array<double,3>,3>{{{-80,-8,64},{-8,8,128},{8,80,64}}}) {
      const int n=static_cast<int>(panel[2]);
      const double mid=.5*(panel[0]+panel[1]),half=.5*(panel[1]-panel[0]);
      for(int i=0;i<n;++i) {
        double z=std::cos(pi*(i+.75)/(n+.5)),derivative=0;
        for(int iteration=0;iteration<20;++iteration) {
          double p=1,previous=0;
          for(int k=1;k<=n;++k) {const double old=p;p=((2*k-1)*z*p-(k-1)*previous)/k;previous=old;}
          derivative=n*(z*p-previous)/(z*z-1);
          const double correction=p/derivative;z-=correction;
          if(std::abs(correction)<2e-16)break;
        }
        r.x.push_back(mid+half*z);
        r.w.push_back(half*2/((1-z*z)*derivative*derivative));
      }
    }
    return r;
  }();
  return result;
}
std::array<double,2> degenerate_density_integrals(double eta) {
  const auto& q=fermi_rule();double f=0,df=0;
  for(std::size_t i=0;i<q.x.size();++i) {
    const double e=std::exp(-std::abs(q.x[i]));
    const double weight=q.w[i]*e/((1+e)*(1+e))*std::sqrt(eta+q.x[i]);
    // Integration by parts: integral sqrt(x) f = 2/3 integral x^(3/2) f(1-f).
    f+=(2./3)*(eta+q.x[i])*weight;df+=weight;
  }
  return {f,df};
}
using detail::Differential;
using std::sqrt;using std::exp;using std::log;using std::log1p;using std::pow;using std::cbrt;
double value(double x) {return x;}
template<std::size_t N> double value(const Differential<N>& x) {return x.value;}
bool finite(double x) {return std::isfinite(x);}
template<std::size_t N> bool finite(const Differential<N>& x) {
  if(!std::isfinite(x.value)) return false;
  for(double d:x.d) if(!std::isfinite(d)) return false;
  return true;
}
template<class S> void positive(const S& x) {require(finite(x) && value(x)>0,"positive finite scale required");}
template<class S> S magnitude(const S& x) {return value(x)>=0 ? x : -x;}
template<class S> S positive_part(const S& x) {return value(x)>0 ? x : S(0);}
bool exactly_zero(double x) {return x==0;}
template<std::size_t N> bool exactly_zero(const Differential<N>& x) {
  if(x.value!=0)return false;
  return std::all_of(x.d.begin(),x.d.end(),[](double d) {return d==0;});
}

template<class S> struct Matrix {
  std::size_t rows{},cols{};
  std::vector<S> a;
  Matrix(std::size_t r,std::size_t c):rows(r),cols(c),a(r*c) {}
  S& operator()(std::size_t i,std::size_t j) {return a[i*cols+j];}
  S operator()(std::size_t i,std::size_t j) const {return a[i*cols+j];}
};
template<std::size_t N> Matrix<Differential<N>> compose_binary_response(
    const Matrix<Differential<2>>& local,
    const Differential<N>& x,const Differential<N>& y) {
  Matrix<Differential<N>> out(local.rows,local.cols);
  for(std::size_t i=0;i<local.a.size();++i) {
    out.a[i].value=local.a[i].value;
    for(std::size_t k=0;k<N;++k)
      out.a[i].d[k]=local.a[i].d[0]*x.d[k]+local.a[i].d[1]*y.d[k];
  }
  return out;
}
template<class S> Matrix<S> cholesky(const Matrix<S>& a) {
  Matrix<S> l(a.rows,a.cols);
  for(std::size_t i=0;i<a.rows;++i) for(std::size_t j=0;j<=i;++j) {
    S v=a(i,j);
    for(std::size_t k=0;k<j;++k) v-=l(i,k)*l(j,k);
    if(i==j) {positive(v);l(i,j)=sqrt(v);}
    else l(i,j)=v/l(j,j);
  }
  return l;
}
template<class S> Matrix<S> solve(const Matrix<S>& a,const Matrix<S>& rhs,double& error) {
  require(a.rows==a.cols && rhs.rows==a.rows,"matrix dimensions differ");
  const std::size_t n=a.rows;
  std::vector<S> s(n);
  Matrix<S> scaled(n,n),r(rhs.rows,rhs.cols),x(rhs.rows,rhs.cols);
  for(std::size_t i=0;i<n;++i) {positive(a(i,i));s[i]=sqrt(a(i,i));}
  for(std::size_t i=0;i<n;++i) for(std::size_t j=0;j<n;++j)
    scaled(i,j)=a(i,j)/s[i]/s[j];
  const auto l=cholesky(scaled);
  for(std::size_t k=0;k<rhs.cols;++k) {
    for(std::size_t i=0;i<n;++i) {
      S v=rhs(i,k)/s[i];
      for(std::size_t j=0;j<i;++j) v-=l(i,j)*r(j,k);
      r(i,k)=v/l(i,i);
    }
    for(std::size_t i=n;i-->0;) {
      S v=r(i,k);
      for(std::size_t j=i+1;j<n;++j) v-=l(j,i)*x(j,k);
      x(i,k)=v/l(i,i);
    }
  }
  double an=0,xn=0,bn=0,rn=0;
  for(std::size_t i=0;i<n;++i) {
    double ar=0,xr=0,br=0,rr=0;
    for(std::size_t j=0;j<n;++j) ar+=std::abs(value(scaled(i,j)));
    for(std::size_t k=0;k<rhs.cols;++k) {
      const double b=value(rhs(i,k)/s[i]);double v=-b;
      for(std::size_t j=0;j<n;++j) v+=value(scaled(i,j))*value(x(j,k));
      xr+=std::abs(value(x(i,k)));br+=std::abs(b);rr+=std::abs(v);
    }
    an=std::max(an,ar);xn=std::max(xn,xr);bn=std::max(bn,br);rn=std::max(rn,rr);
  }
  const double residual=(an*xn+bn)>0 ? rn/(an*xn+bn) : 0;
  require(std::isfinite(residual) && residual<1e-12,"linear solve residual failed");
  error=std::max(error,residual);
  for(std::size_t i=0;i<n;++i) for(std::size_t k=0;k<rhs.cols;++k) {
    x(i,k)/=s[i];require(finite(x(i,k)),"nonfinite linear response");
  }
  return x;
}
template<class S> struct Mixture {
  std::vector<S> x,n;
  std::vector<double> mass,z;
  std::vector<std::size_t> independent,output;
  std::size_t reference{};
  S ne{},nz2{};
  Mixture(S rho,S X,S Y3,S Z) {
    positive(rho);
    for(S v:{X,Y3,Z}) require(finite(v) && value(v)>=0,"negative mass fraction");
    const S Y4=1-X-Y3-Z;positive(Y4);
    auto add=[&](S fraction,double mass_number,double charge) {
      if(value(fraction)==0) return;
      x.push_back(fraction);mass.push_back(mass_number);z.push_back(charge);
      n.push_back(rho/mu*fraction/mass_number);
      ne+=n.back()*charge;nz2+=n.back()*charge*charge;
    };
    if(value(X)>0) {independent.push_back(x.size());output.push_back(0);add(X,1,1);}
    if(value(Y3)>0) {independent.push_back(x.size());output.push_back(1);add(Y3,3,2);}
    reference=x.size();add(Y4,4,2);
#if defined(EMBER_TWO_METAL_COLLISIONS) && EMBER_TWO_METAL_COLLISIONS
    // Collision carriers, not physical isotopes. Match number/charge moments
    // through cubic order and metal mass and mass-weighted charge. This also
    // approximates the ion contribution to static screening. The EOS and
    // nuclear inventory retain the physical mixture.
    struct Representative {double fraction,mass_number,charge;};
    constexpr std::array<Representative,2> representative{{
      {0.82531077145474385,15.160180402274264,7.5942225823740097},
      {0.17468922854525681,45.470377851069671,21.681166798218783},
    }};
    for(const auto& metal:representative) add(Z*metal.fraction,metal.mass_number,metal.charge);
#else
    for(const auto& metal:gs98_metals) add(Z*metal.fraction,metal.mass_number,metal.charge);
#endif
    positive(ne);positive(nz2);
  }
};
template<class S> S occupation(S eta,S x) {
  const S z=exp(-magnitude(x-eta));
  return value(x)>=value(eta) ? z/(1+z) : 1/(1+z);
}
template<class S> S occupation_derivative(S eta,S x) {
  const S z=exp(-magnitude(x-eta));return z/((1+z)*(1+z));
}
template<class S> S bracket(S b) {
  if(value(b)<1e-3) return b*b*(.5+b*(-2./3+b*(.75+b*(-.8+b*(5./6+b*(-6./7+b*7./8))))));
  return log1p(b)-b/(1+b);
}
template<class S> std::vector<S> spline_basis(const std::vector<double>& t,S x) {
  require(finite(x) && value(x)>=t.front() && value(x)<=t.back(),"electron pair query outside table");
  std::vector<S> b(t.size()-1);
  for(std::size_t i=0;i<b.size();++i)
    b[i]=(value(x)>=t[i] && value(x)<t[i+1]) || (value(x)==t.back() && t[i]<value(x) && t[i+1]==value(x)) ? 1 : 0;
  for(std::size_t d=1;d<=3;++d) for(std::size_t i=0;i<t.size()-d-1;++i) {
    const double low=t[i+d]-t[i],high=t[i+d+1]-t[i+1];
    b[i]=(low>0 ? (x-t[i])*b[i]/low : S(0))+(high>0 ? (t[i+d+1]-x)*b[i+1]/high : S(0));
  }
  b.resize(t.size()-4);return b;
}
struct Polynomial {
  std::vector<double> x,c;
  std::size_t order{};
  template<class S> std::array<S,4> eval(S v) const {
    require(value(v)>=x.front() && value(v)<=x.back(),"ion collision query outside table");
    const std::size_t count=x.size()-1;
    const auto upper=std::upper_bound(x.begin(),x.end(),value(v));
    const auto i=std::min(count-1,static_cast<std::size_t>(upper-x.begin()-1));
    std::array<S,4> out{};
    for(std::size_t k=0;k<order;++k) for(std::size_t m=0;m<4;++m)
      out[m]=out[m]*(v-x[i])+c[(k*count+i)*4+m];
    for(S& y:out) {y=exp(y);positive(y);}return out;
  }
};
template<class S,std::size_t Species=2> struct Response {
  std::array<std::array<S,Species+1>,Species+1> mobility{};
  std::array<S,Species> transport_enthalpy{};
  std::array<bool,Species> active_species{};
  S conductivity{},energy_scale{},eta{},electron_density{},b_thermal{};
  double maximum_solve_backward_error{};
};
template<class S> S screened_length(S T,S rho,S X,S Y3,S Z,S stiffness,bool include_ions) {
  positive(T);positive(stiffness);const Mixture<S> mixture(rho,X,Y3,Z);
  S inverse=4*pi*e2*mixture.ne/stiffness;
  if(include_ions) for(std::size_t i=0;i<mixture.x.size();++i) {
    const double z=mixture.z[i];const S radius=cbrt(3*z/(4*pi*mixture.ne));
    const S gamma=z*z*e2/(radius*kb*T);
    inverse+=4*pi*e2*mixture.n[i]*z*z/(kb*T*(1+3*gamma));
  }
  positive(inverse);return 1/sqrt(inverse);
}
} // namespace

template<class S> struct GroupCore {
  std::vector<std::vector<S>> mobility;std::vector<S> transport_enthalpy;S conductivity{},energy_scale{};
  std::size_t light{};int omitted_trace_pairs{},direct_trace_pairs{};double maximum_trace_log10_strength{},maximum_solve_backward_error{};
};
struct ScreenedCollisionTransport::Data {
  std::vector<double> tx,ty,coeff,jx,jw,gx,gw;
  Polynomial base,extension;
  double density_min{},density_max{};
  ElectronPairs pair_model;
  double maximum_eta{};
  explicit Data(const std::string& path,ElectronPairs model):pair_model(model) {
    std::ifstream f(path);std::string version;f>>version;
    require(version=="EMBER_COLLISION_TRANSPORT_V1","unsupported table format");
    auto count=[&]() {std::size_t n=0;f>>n;require(f.good() && n>=4 && n<=4096,"invalid table dimension");return n;};
    auto read=[&](std::vector<double>& a,std::size_t n) {
      a.resize(n);for(double& x:a) {f>>x;require(f.good() && std::isfinite(x),"invalid table value");}
    };
    auto increasing=[](const std::vector<double>& a,bool repeated) {
      for(std::size_t i=1;i<a.size();++i)
        require(repeated ? a[i]>=a[i-1] : a[i]>a[i-1],"unordered table grid");
      require(a.back()>a.front(),"empty table interval");
    };
    const auto nx=count(),ny=count();
    require(nx<=64 && ny<=64,"excessive pair spline size");
    read(tx,nx);read(ty,ny);increasing(tx,true);increasing(ty,true);
    require(tx[3]==tx.front() && tx[nx-4]==tx.back() && ty[3]==ty.front() && ty[ny-4]==ty.back(),"nonclamped spline");
    read(coeff,45*(nx-4)*(ny-4));
    for(auto* p:{&base,&extension}) {
      const auto n=count();p->order=count();
      require(p->order<=6,"unsupported ion polynomial order");
      read(p->x,n);read(p->c,(n-1)*p->order*4);increasing(p->x,false);
    }
    require(base.x.back()==extension.x.front(),"ion interpolation join differs");
    auto n=count();read(jx,n);read(jw,n);n=count();read(gx,n);read(gw,n);
    for(const auto* weights:{&jw,&gw}) for(double w:*weights) positive(w);
    for(const auto* nodes:{&jx,&gx}) {increasing(*nodes,false);require(nodes->front()>-1 && nodes->back()<1,"invalid quadrature node");}
    f>>std::ws;require(f.eof(),"trailing table content");
    if(pair_model==ElectronPairs::degenerate_limit)
      require(tx.back()>=2048,"degenerate pair limit requires a table through eta2048");
    maximum_eta=pair_model==ElectronPairs::degenerate_limit?std::max(tx.back(),65536.):tx.back();
    density_min=fhalf(tx.front());density_max=fhalf(maximum_eta);
  }
  template<class S> S omitted_pair_fraction(S eta,S b) const {
    if(pair_model!=ElectronPairs::degenerate_limit || value(eta)<=512)return S(0);
    const S q=eta*b;
    if(value(q)>=80)return S(0);
    const auto rising=[](S x,double lo,double hi) -> S {
      if(value(x)<=lo)return S(0);
      if(value(x)>=hi)return S(1);
      const S u=(x-lo)/(hi-lo);return u*u*(3-2*u);
    };
    // In this bounded limit direct Born/Pauli integrations find a negligible
    // electron-pair correction to the retained current/heat response. Keep
    // electron-ion scattering and its full derivatives. The source table is
    // still required everywhere the pair term has nonzero weight.
    return rising(log(eta),std::log(512.),std::log(1024.))
        *(1-rising(log(q),std::log(40.),std::log(80.)));
  }
  template<class S> Matrix<S> pair(S eta,S bthermal) const {
    if constexpr(std::is_same_v<S,Differential<6>>) {
      // This matrix depends on two variables. Differentiate those once,
      // then apply the chain rule to the six external state coordinates.
      using Local=Differential<2>;
      return compose_binary_response(pair(Local::variable(eta.value,0),
          Local::variable(bthermal.value,1)),eta,bthermal);
    }
    positive(bthermal);
    const S retained=1-omitted_pair_fraction(eta,bthermal);
    if(exactly_zero(retained))return Matrix<S>(10,10);
    // v2 (solar-grid-v2-dec07): outside the pair table the nearest edge value is used, with zero
    // slope in that coordinate, instead of stopping the star.
    S table_eta=eta,table_log_b=log(bthermal);
    if(value(table_eta)>tx.back())table_eta=tx.back();
    if(value(table_eta)<tx.front())table_eta=tx.front();
    if(value(table_log_b)>ty.back())table_log_b=ty.back();
    if(value(table_log_b)<ty.front())table_log_b=ty.front();
    const auto bx=spline_basis(tx,table_eta),by=spline_basis(ty,table_log_b);
    // Cubic splines have local support. Retain every nonzero value or
    // derivative, in the original summation order, and reuse the products
    // across the 45 coefficient surfaces. No small term is discarded.
    struct Weight {std::size_t index;S value;};
    std::vector<Weight> weights;weights.reserve(16);
    for(std::size_t a=0;a<bx.size();++a) if(!exactly_zero(bx[a]))
      for(std::size_t b=0;b<by.size();++b) if(!exactly_zero(by[b]))
        weights.push_back({a*by.size()+b,bx[a]*by[b]});
    Matrix<S> lower(9,9),ee(10,10);std::size_t k=0;
    for(std::size_t i=0;i<9;++i) {
      for(std::size_t j=0;j<=i;++j,++k) {
        S v=0;
        for(const auto& weight:weights)
          v+=weight.value*coeff[k*bx.size()*by.size()+weight.index];
        lower(i,j)=v;
      }
      const S diagonal=exp(lower(i,i));positive(diagonal);
      for(std::size_t j=0;j<i;++j) lower(i,j)*=diagonal;
      lower(i,i)=diagonal;
    }
    for(std::size_t i=0;i<9;++i) for(std::size_t j=0;j<=i;++j) {
      S v=0;for(std::size_t a=0;a<=j;++a) v+=lower(i,a)*lower(j,a);
      ee(i+1,j+1)=ee(j+1,i+1)=retained*v;
    }
    return ee;
  }
  double fhalf(double eta) const {
    if(eta>=128)return degenerate_density_integrals(eta)[0];
    const double upper=std::sqrt(std::max(eta,0.)+80.);double value=0;
    for(std::size_t i=0;i<gx.size();++i) {
      const double t=(gx[i]+1)*upper/2;
      value+=gw[i]*upper*t*t*occupation(eta,t*t);
    }
    return value;
  }
  double eta(double ne,double T) const {
    const double target=ne/(std::pow(2*me*kb*T,1.5)/(2*pi*pi*hbar*hbar*hbar));
    double lo=tx.front(),hi=maximum_eta;
    // v2 (solar-grid-v2-dec07): outside the pair table's degeneracy range the nearest end is used
    // (eta = -2 on the classical side, 4096 on the degenerate side) instead of stopping the star.
    require(std::isfinite(target) && target>0,"electron density outside pair-table degeneracy range");
    if(target<=density_min)return lo;
    if(target>=density_max)return hi;
    // Boltzmann and degenerate limits seed a bracketed Newton solve. Every
    // iterate uses the original quadrature; the table-domain check is exact.
    const double classical=std::log(target/(std::sqrt(pi)/2));
    double x=std::clamp(classical<0?classical:std::pow(1.5*target,2./3),lo,hi);
    constexpr double tolerance=8*std::numeric_limits<double>::epsilon();
    for(int iteration=0;iteration<64;++iteration) {
      double f=0,df=0;
      if(x>=128) {
        const auto v=degenerate_density_integrals(x);f=v[0];df=v[1];
      } else {
        const double upper=std::sqrt(std::max(x,0.)+80.);
        for(std::size_t i=0;i<gx.size();++i) {
          const double t=(gx[i]+1)*upper/2,w=gw[i]*upper*t*t;
          f+=w*occupation(x,t*t);
          df+=w*occupation_derivative(x,t*t);
        }
      }
      const double residual=f-target;
      if(std::abs(residual)<=tolerance*target)return x;
      if(residual>0)hi=x;else lo=x;
      if(hi-lo<=tolerance*std::max(1.,std::abs(x)))return (lo+hi)/2;
      const double trial=x-residual/df;
      x=std::isfinite(trial) && trial>lo && trial<hi?trial:(lo+hi)/2;
    }
    throw std::domain_error("collision transport: electron-density inversion did not converge");
  }

  template<class S> S chemical_eta(S ne,S T) const {
    const double eta_value=eta(value(ne),value(T));
    if constexpr(std::is_same_v<S,double>) return eta_value;
    else {
      double derivative=0;
      if(eta_value>=128)derivative=degenerate_density_integrals(eta_value)[1];
      else {
        const double upper=std::sqrt(std::max(eta_value,0.)+80.);
        for(std::size_t i=0;i<gx.size();++i) {
          const double t=(gx[i]+1)*upper/2;
          derivative+=gw[i]*upper*t*t*occupation_derivative(eta_value,t*t);
        }
      }
      positive(derivative);const double ratio=fhalf(eta_value)/derivative;
      S out(eta_value);
      for(std::size_t k=0;k<out.d.size();++k)
        out.d[k]=ratio*(ne.d[k]/ne.value-1.5*T.d[k]/T.value);
      return out;
    }
  }
  template<class S> Matrix<S> electron_ion(S eta,S bthermal) const {
    if constexpr(std::is_same_v<S,Differential<6>>) {
      using Local=Differential<2>;
      return compose_binary_response(electron_ion(Local::variable(eta.value,0),
          Local::variable(bthermal.value,1)),eta,bthermal);
    }
    const bool centered=value(eta)>=128;
    const auto& rule=fermi_rule();
    const std::size_t count=centered?rule.x.size():jx.size();
    const S length=positive_part(eta)+80.;
    std::vector<S> x(count),w(count);
    S norm=0,mean=0,variance=0;
    for(std::size_t i=0;i<count;++i) {
      if(centered) {
        x[i]=eta+rule.x[i];
        w[i]=rule.w[i]*pow(x[i],1.5)*occupation_derivative(eta,x[i]);
      } else {
        x[i]=(jx[i]+1)*length/2;
        w[i]=jw[i]*pow(length/2,2.5)*occupation_derivative(eta,x[i]);
      }
      norm+=w[i];mean+=w[i]*(x[i]-eta);
    }
    positive(norm);mean/=norm;
    for(std::size_t i=0;i<count;++i) {w[i]/=norm;variance+=w[i]*pow(x[i]-eta-mean,2);}
    positive(variance);const S sd=sqrt(variance);
    Matrix<S> q(10,count);std::array<S,10> alpha{},beta{};beta[1]=1;
    for(std::size_t i=0;i<count;++i) {x[i]=(x[i]-eta-mean)/sd;q(0,i)=1;q(1,i)=x[i];}
    for(std::size_t n=1;n<9;++n) {
      for(std::size_t i=0;i<count;++i) alpha[n]+=w[i]*x[i]*q(n,i)*q(n,i);
      S v=0;
      for(std::size_t i=0;i<count;++i) {
        q(n+1,i)=(x[i]-alpha[n])*q(n,i)-beta[n]*q(n-1,i);
        v+=w[i]*q(n+1,i)*q(n+1,i);
      }
      positive(v);beta[n+1]=sqrt(v);
      for(std::size_t i=0;i<count;++i) q(n+1,i)/=beta[n+1];
    }
    Matrix<S> out(10,10);const S upper=sqrt(length);
    const std::size_t integral_count=centered?rule.x.size():gx.size();
    for(std::size_t i=0;i<integral_count;++i) {
      const S t=centered?S(0):(gx[i]+1)*upper/2;
      const S energy=centered?eta+rule.x[i]:t*t,u=(energy-eta-mean)/sd;
      const S measure=centered?S(rule.w[i]):gw[i]*upper*t;
      const S weight=measure*occupation_derivative(eta,energy)*bracket(bthermal*energy);
      std::array<S,10> p{1,u};
      for(std::size_t n=1;n<9;++n) p[n+1]=((u-alpha[n])*p[n]-beta[n]*p[n-1])/beta[n+1];
      p[1]/=sd;
      for(std::size_t a=0;a<10;++a) for(std::size_t b=0;b<=a;++b) out(a,b)+=weight*p[a]*p[b];
    }
    for(std::size_t a=0;a<10;++a) for(std::size_t b=0;b<a;++b) out(b,a)=out(a,b);
    return out;
  }
  template<bool Metals=false,class S> Response<S,Metals?3:2> evaluate(S T,S rho,S X,S Y3,S Z,S length) const;
  template<class S> GroupCore<S> group_core(S T,S rho,S X,S Y3,const std::vector<S>& Zg,S length,const MetalGroupDefinition&) const;
};

template<bool Metals,class S> Response<S,Metals?3:2> ScreenedCollisionTransport::Data::evaluate(S T,S rho,S X,S Y3,S Z,S length) const {
  positive(T);positive(length);Mixture<S> mix(rho,X,Y3,Z);
  // Use the more abundant of H and He4 as the zero-mass-flux reference.
  // The constrained subspace and mobility are unchanged in exact
  // arithmetic; a trace reference would make the friction matrix condition
  // number ~1/X(He4). Results are mapped back to the (H, He3, Z) basis below.
  const auto old_independent=mix.independent,old_output=mix.output;
  const bool swap=value(X)>0 && value(X)>value(mix.x[mix.reference]);
  const bool has_he3=value(Y3)>0;const std::size_t metal_begin=mix.reference+1;
  if(swap) {
    const std::size_t h=mix.independent[0],he4=mix.reference;
    mix.independent.clear();mix.output.clear();
    if(has_he3){mix.independent.push_back(old_independent[1]);mix.output.push_back(1);}
    mix.independent.push_back(he4);mix.output.push_back(1);  // placeholder; remapped below
    mix.reference=h;
  }
#if defined(EMBER_TWO_METAL_COLLISIONS) && EMBER_TWO_METAL_COLLISIONS
  // Retain the physical mixture's table domain even when its representative
  // charges occupy a smaller interval.
  const double minimum_charge=value(X)>0 ? 1. : 2.;
  const double maximum_charge=value(Z)>0 ? 28. : 2.;
  const double denominator=kb*value(T)*value(length);
  const double minimum_strength=std::log(minimum_charge*minimum_charge*e2/denominator)/std::log(10.);
  const double maximum_strength=std::log(maximum_charge*maximum_charge*e2/denominator)/std::log(10.);
  require(minimum_strength>=base.x.front() && maximum_strength<=extension.x.back(),
      "full GS98 ion collision query outside table");
#endif
  constexpr std::size_t species=Metals?3:2;
  Response<S,species> result;result.electron_density=mix.ne;result.energy_scale=kb/mu*T;
  result.eta=chemical_eta(mix.ne,T);result.b_thermal=8*me*kb*T*length*length/(hbar*hbar);
  auto ee=pair(result.eta,result.b_thermal);
  const auto ei=electron_ion(result.eta,result.b_thermal);
  const S ratio=mix.ne/mix.nz2;
  for(std::size_t i=0;i<10;++i) for(std::size_t j=0;j<10;++j) ee(i,j)=ei(i,j)+ratio*ee(i,j);
  Matrix<S> identity(10,2);identity(0,0)=identity(1,1)=1;
  const auto response=solve(ee,identity,result.maximum_solve_backward_error);
  Matrix<S> reduced(2,2),id2(2,2);id2(0,0)=id2(1,1)=1;
  for(std::size_t i=0;i<2;++i) for(std::size_t j=0;j<2;++j) reduced(i,j)=(response(i,j)+response(j,i))/2;
  const auto electron_collision=solve(reduced,id2,result.maximum_solve_backward_error);
  const auto count=mix.x.size(),light=mix.independent.size();
  const bool moving_metals=Metals && value(Z)>0;
  const auto nc=light+std::size_t(moving_metals),size=nc+count+1;
  Matrix<S> velocity(count+1,nc),m(size,size);
  for(std::size_t c=0;c<light;++c) {
    const auto i=mix.independent[c];if(!swap)result.active_species[mix.output[c]]=true;
    velocity(i,c)=1;velocity(mix.reference,c)=-mix.x[i]/mix.x[mix.reference];
    velocity(count,c)=rho/mu*mix.x[i]*(mix.z[i]/mix.mass[i]-mix.z[mix.reference]/mix.mass[mix.reference])/mix.ne;
  }
  if(moving_metals) {
    result.active_species[2]=true;
    // One group velocity is the generalized coordinate. Its conjugate flux
    // is rho*Z*v_Z. The reference species balances the total group mass; the
    // electron velocity cancels the resulting charge current exactly.
    S charge=0;
    // Metals follow He4 in the mixture ordering, whichever species is the reference.
    for(std::size_t i=metal_begin;i<count;++i) {
      velocity(i,light)=1;
      charge+=mix.x[i]*(mix.z[i]/mix.mass[i]-mix.z[mix.reference]/mix.mass[mix.reference]);
    }
    velocity(mix.reference,light)=-Z/mix.x[mix.reference];
    velocity(count,light)=rho/mu*charge/mix.ne;
  }
  for(std::size_t i=0;i<count;++i) for(std::size_t j=i;j<count;++j) {
    const double mi=mix.mass[i],mj=mix.mass[j],total=mi+mj,redmass=mu*(mi*mj/total);
    const double interaction=mix.z[i]*mix.z[j]*e2;
    const S logstrength=log(interaction/(kb*T*length))/std::log(10.);
    const auto moments=(value(logstrength)<=base.x.back()?base:extension).eval(logstrength);
    const S omega=std::sqrt(2*pi/redmass)*interaction*interaction/pow(kb*T,1.5)*moments[0];
    const S drag=16./3*mix.n[i]*mix.n[j]*redmass*omega;
    const S z=1-.4*moments[1]/moments[0];
    const S zp=2.5-2*moments[1]/moments[0]+.4*moments[2]/moments[0],zpp=moments[3]/moments[0];
    require(value(drag)>=0 && value(zp)>=0 && value(zpp)>=0,"negative ion collision coefficient");
    if(i==j) {m(nc+i,nc+i)+=.16*drag*zpp;continue;}
    for(std::size_t a=0;a<nc;++a) {
      const S diff=velocity(i,a)-velocity(j,a);
      for(std::size_t b=0;b<nc;++b) m(a,b)+=drag*diff*(velocity(i,b)-velocity(j,b));
      m(a,nc+i)-=drag*z*mj/total*diff;m(a,nc+j)+=drag*z*mi/total*diff;
    }
    m(nc+i,nc+i)+=.4*drag*(3*mi*mi+mj*mj*zp+.8*mi*mj*zpp)/(total*total);
    m(nc+j,nc+j)+=.4*drag*(3*mj*mj+mi*mi*zp+.8*mi*mj*zpp)/(total*total);
    const S cross=-.4*drag*mi*mj*(3+zp-.8*zpp)/(total*total);
    m(nc+i,nc+j)+=cross;m(nc+j,nc+i)+=cross;
  }
  for(std::size_t a=0;a<nc;++a) for(std::size_t i=0;i<count;++i) m(nc+i,a)=m(a,nc+i);
  const S prefactor=2*me*me*e2*e2*mix.nz2/(3*pi*hbar*hbar*hbar);
  std::vector<S> mean(nc),relative(nc);
  for(std::size_t a=0;a<nc;++a) {
    for(std::size_t i=0;i<count;++i) mean[a]+=mix.n[i]*mix.z[i]*mix.z[i]/mix.nz2*velocity(i,a);
    relative[a]=velocity(count,a)-mean[a];
  }
  for(std::size_t i=0;i<count;++i) {
    const S weight=mix.n[i]*mix.z[i]*mix.z[i]/mix.nz2;
    for(std::size_t a=0;a<nc;++a) for(std::size_t b=0;b<nc;++b)
      m(a,b)+=prefactor*ei(0,0)*weight*(velocity(i,a)-mean[a])*(velocity(i,b)-mean[b]);
    m(nc+i,nc+i)+=1.2*prefactor*ei(0,0)*weight;
  }
  for(std::size_t a=0;a<nc;++a) {
    for(std::size_t b=0;b<nc;++b) m(a,b)+=prefactor*electron_collision(0,0)*relative[a]*relative[b];
    m(a,size-1)=m(size-1,a)=prefactor*(electron_collision(0,1)+electron_collision(1,0))/2*relative[a];
  }
  m(size-1,size-1)=prefactor*electron_collision(1,1);
  Matrix<S> g(nc+1,size),rhs(size,nc+1);
  for(std::size_t a=0;a<light;++a) g(a,a)=rho*mix.x[mix.independent[a]];
  if(moving_metals)g(light,light)=rho*Z;
  for(std::size_t i=0;i<count;++i) g(nc,nc+i)=mix.n[i]*kb*T/result.energy_scale;
  g(nc,size-1)=mix.ne*kb*T/result.energy_scale;
  for(std::size_t i=0;i<size;++i) for(std::size_t a=0;a<=nc;++a) rhs(i,a)=g(a,i);
  const auto variables=solve(m,rhs,result.maximum_solve_backward_error);
  Matrix<S> mobility(nc+1,nc+1);
  for(std::size_t a=0;a<=nc;++a) for(std::size_t b=0;b<=a;++b) {
    S v=0;for(std::size_t i=0;i<size;++i) v+=(g(a,i)*variables(i,b)+g(b,i)*variables(i,a))*T/2;
    mobility(a,b)=mobility(b,a)=v;
  }
  // Conductivity is the Schur complement of the heat entry, invariant under the
  // species-coordinate change; eliminate in the solved (work) basis, where a
  // trace reference mode lies along one coordinate and diagonal scaling keeps
  // the elimination regular. Enthalpies map back as h_old = A^-T h_work.
  Matrix<S> normalized(nc+1,nc+1);std::vector<S> scale(nc+1);
  for(std::size_t a=0;a<=nc;++a) {positive(mobility(a,a));scale[a]=sqrt(mobility(a,a));}
  for(std::size_t a=0;a<=nc;++a) for(std::size_t b=0;b<=nc;++b) normalized(a,b)=mobility(a,b)/scale[a]/scale[b];
  const auto chol=cholesky(normalized);
  result.conductivity=pow(result.energy_scale/T*scale[nc]*chol(nc,nc),2);
  std::vector<S> enthalpy(nc);
  if(nc) {
    Matrix<S> a(nc,nc),b(nc,1);
    for(std::size_t i=0;i<nc;++i) {b(i,0)=normalized(i,nc);for(std::size_t j=0;j<nc;++j) a(i,j)=normalized(i,j);}
    const auto h=solve(a,b,result.maximum_solve_backward_error);
    for(std::size_t i=0;i<nc;++i) enthalpy[i]=result.energy_scale*scale[nc]/scale[i]*h(i,0);
  }
  if(swap) {
    // Work fluxes (J_He3?, J_He4, J_Z?, J_q); old (J_H, J_He3?, J_Z?, J_q) with
    // J_H = -(J_He3 + J_He4 + J_Z). L_old = A L_work A^T, A of entries 0 and +-1.
    const std::size_t he4_work=has_he3?1:0;
    const S h4=enthalpy[he4_work];
    std::vector<S> old_enthalpy(nc);
    old_enthalpy[0]=-h4;
    if(has_he3)old_enthalpy[1]=enthalpy[0]-h4;
    if(moving_metals)old_enthalpy[light]=enthalpy[light]-h4;
    enthalpy=std::move(old_enthalpy);
    Matrix<S> A(nc+1,nc+1);
    for(std::size_t b=0;b<light;++b)A(0,b)=-1;  // H row: minus every light work flux
    if(moving_metals)A(0,light)=-1;
    if(has_he3)A(1,0)=1;
    if(moving_metals)A(light,light)=1;
    A(nc,nc)=1;
    Matrix<S> t(nc+1,nc+1),l(nc+1,nc+1);
    for(std::size_t a=0;a<=nc;++a)for(std::size_t b=0;b<=nc;++b){S v=0;for(std::size_t k=0;k<=nc;++k)v+=A(a,k)*mobility(k,b);t(a,b)=v;}
    for(std::size_t a=0;a<=nc;++a)for(std::size_t b=0;b<=nc;++b){S v=0;for(std::size_t k=0;k<=nc;++k)v+=t(a,k)*A(b,k);l(a,b)=v;}
    for(std::size_t a=0;a<=nc;++a)for(std::size_t b=0;b<=nc;++b)mobility(a,b)=(l(a,b)+l(b,a))/2;
    mix.independent=old_independent;mix.output=old_output;
    for(std::size_t c=0;c<light;++c)result.active_species[mix.output[c]]=true;
  }
  for(std::size_t a=0;a<=nc;++a) for(std::size_t b=0;b<=nc;++b) {
    const auto ia=a==nc?species:(a==light?2:mix.output[a]);
    const auto ib=b==nc?species:(b==light?2:mix.output[b]);
    result.mobility[ia][ib]=mobility(a,b);
  }
  for(std::size_t i=0;i<nc;++i) result.transport_enthalpy[i==light?2:mix.output[i]]=enthalpy[i];
  positive(result.conductivity);return result;
}
// Independent metal-group velocities (private; not used by evolution): the production algebra with one generalized
// velocity per group. Group mass fractions are independent variables; each group has fixed internal species weights.
template<class S> GroupCore<S> ScreenedCollisionTransport::Data::group_core(S T,S rho,S X,S Y3,const std::vector<S>& Zg,
    S length,const MetalGroupDefinition& def) const {
  positive(T);positive(length);
  const std::size_t groups=def.groups.size();
  require(groups>0 && Zg.size()==groups,"metal groups required");
  S Z=0;for(const auto& z:Zg){require(value(z)>0,"metal group fractions must be positive");Z+=z;}
  Mixture<S> mix(rho,X,Y3,Z);   // reference He4 = 1-X-Y3-Z; metals are re-added by group below
  mix.x.resize(mix.reference+1);mix.mass.resize(mix.reference+1);mix.z.resize(mix.reference+1);mix.n.resize(mix.reference+1);
  mix.ne=0;mix.nz2=0;for(std::size_t i=0;i<mix.x.size();++i){mix.ne+=mix.n[i]*mix.z[i];mix.nz2+=mix.n[i]*mix.z[i]*mix.z[i];}
  std::vector<int> label;for(std::size_t i=0;i<mix.x.size();++i)label.push_back(-1);
  std::vector<S> group_fraction(Zg);
  auto add=[&](S fraction,double A,double charge,int g) {
    if(!(value(fraction)>0))return;
    mix.x.push_back(fraction);mix.mass.push_back(A);mix.z.push_back(charge);mix.n.push_back(rho/mu*fraction/A);
    mix.ne+=mix.n.back()*charge;mix.nz2+=mix.n.back()*charge*charge;label.push_back(g);
  };
  for(std::size_t a=0;a<groups;++a) {
    double w=0;for(const auto& sp:def.groups[a]){require(sp.weight>0&&sp.mass_number>0&&sp.charge>0,"invalid group species");w+=sp.weight;}
    require(std::abs(w-1)<1e-12,"group species weights must sum to one");
    for(const auto& sp:def.groups[a])add(Zg[a]*sp.weight,sp.mass_number,sp.charge,int(a));
  }
  positive(mix.ne);positive(mix.nz2);
  GroupCore<S> core;int& omitted=core.omitted_trace_pairs;int& direct=core.direct_trace_pairs;double& max_trace=core.maximum_trace_log10_strength;
  max_trace=-1e300;
  Response<S,3> result;result.electron_density=mix.ne;result.energy_scale=kb/mu*T;
  result.eta=chemical_eta(mix.ne,T);result.b_thermal=8*me*kb*T*length*length/(hbar*hbar);
  auto ee=pair(result.eta,result.b_thermal);
  const auto ei=electron_ion(result.eta,result.b_thermal);
  const S ratio=mix.ne/mix.nz2;
  for(std::size_t i=0;i<10;++i) for(std::size_t j=0;j<10;++j) ee(i,j)=ei(i,j)+ratio*ee(i,j);
  Matrix<S> identity(10,2);identity(0,0)=identity(1,1)=1;
  const auto response=solve(ee,identity,result.maximum_solve_backward_error);
  Matrix<S> reduced(2,2),id2(2,2);id2(0,0)=id2(1,1)=1;
  for(std::size_t i=0;i<2;++i) for(std::size_t j=0;j<2;++j) reduced(i,j)=(response(i,j)+response(j,i))/2;
  const auto electron_collision=solve(reduced,id2,result.maximum_solve_backward_error);
  // Optional barycentric trace frame (calibration): one coordinate for group def.barycentric_group; every other ion
  // compensates with a uniform velocity, electrons cancel the current.
  const bool bary=def.barycentric_group>=0;
  require(!bary||def.barycentric_group<static_cast<std::ptrdiff_t>(groups),"barycentric group out of range");
  const std::size_t count=mix.x.size(),light=bary?0:mix.independent.size(),ncoord=bary?1:groups;
  const auto nc=light+ncoord,size=nc+count+1;
  Matrix<S> velocity(count+1,nc),m(size,size);
  for(std::size_t c=0;c<light;++c) {
    const auto i=mix.independent[c];result.active_species[mix.output[c]]=true;
    velocity(i,c)=1;velocity(mix.reference,c)=-mix.x[i]/mix.x[mix.reference];
    velocity(count,c)=rho/mu*mix.x[i]*(mix.z[i]/mix.mass[i]-mix.z[mix.reference]/mix.mass[mix.reference])/mix.ne;
  }
  if(bary) {
    const std::size_t g=def.barycentric_group;const S Za=group_fraction[g];S current=0;
    for(std::size_t i=0;i<count;++i){velocity(i,0)=label[i]==int(g)?S(1):-Za/(1-Za);current+=mix.n[i]*mix.z[i]*velocity(i,0);}
    velocity(count,0)=current/mix.ne;
  }
  else for(std::size_t a=0;a<groups;++a) {
    S charge=0;
    for(std::size_t i=0;i<count;++i) if(label[i]==int(a)) {
      velocity(i,light+a)=1;
      charge+=mix.x[i]*(mix.z[i]/mix.mass[i]-mix.z[mix.reference]/mix.mass[mix.reference]);
    }
    velocity(mix.reference,light+a)=-group_fraction[a]/mix.x[mix.reference];
    velocity(count,light+a)=rho/mu*charge/mix.ne;
  }
  for(std::size_t i=0;i<count;++i) for(std::size_t j=i;j<count;++j) {
    const double mi=mix.mass[i],mj=mix.mass[j],total=mi+mj,redmass=mu*(mi*mj/total);
    const double interaction=mix.z[i]*mix.z[j]*e2;
    const S logstrength=log(interaction/(kb*T*length))/std::log(10.);
    const bool trace_pair=label[i]>=int(def.first_trace)||label[j]>=int(def.first_trace);
    if(trace_pair)max_trace=std::max(max_trace,value(logstrength));
    std::array<S,4> moments;
    if(value(logstrength)>extension.x.back()&&trace_pair) {
      const auto& gx=def.direct_log10_strength;
      if(gx.size()<2||value(logstrength)>gx.back()||value(logstrength)<gx.front()) {
        require(def.omit_missing_trace_drag,"trace collision pair beyond the table and the direct-moment grid (missing required drag)");
        ++omitted;continue;}
      const std::size_t k=std::min<std::size_t>(gx.size()-2,std::upper_bound(gx.begin(),gx.end(),value(logstrength))-gx.begin()-1);
      const double t=(value(logstrength)-gx[k])/(gx[k+1]-gx[k]);
      // Linear in log10(strength) between direct source points, carried through the derivative type.
      for(std::size_t m=0;m<4;++m){const double s0=def.direct_log_moments[k][m],s1=def.direct_log_moments[k+1][m];
        moments[m]=exp(s0+(s1-s0)*(logstrength-gx[k])/(gx[k+1]-gx[k]));}
      (void)t;
      ++direct;
    } else moments=(value(logstrength)<=base.x.back()?base:extension).eval(logstrength);
    const S omega=std::sqrt(2*pi/redmass)*interaction*interaction/pow(kb*T,1.5)*moments[0];
    const S drag=16./3*mix.n[i]*mix.n[j]*redmass*omega;
    const S z=1-.4*moments[1]/moments[0];
    const S zp=2.5-2*moments[1]/moments[0]+.4*moments[2]/moments[0],zpp=moments[3]/moments[0];
    require(value(drag)>=0 && value(zp)>=0 && value(zpp)>=0,"negative ion collision coefficient");
    if(i==j) {m(nc+i,nc+i)+=.16*drag*zpp;continue;}
    for(std::size_t a=0;a<nc;++a) {
      const S diff=velocity(i,a)-velocity(j,a);
      for(std::size_t b=0;b<nc;++b) m(a,b)+=drag*diff*(velocity(i,b)-velocity(j,b));
      m(a,nc+i)-=drag*z*mj/total*diff;m(a,nc+j)+=drag*z*mi/total*diff;
    }
    m(nc+i,nc+i)+=.4*drag*(3*mi*mi+mj*mj*zp+.8*mi*mj*zpp)/(total*total);
    m(nc+j,nc+j)+=.4*drag*(3*mj*mj+mi*mi*zp+.8*mi*mj*zpp)/(total*total);
    const S cross=-.4*drag*mi*mj*(3+zp-.8*zpp)/(total*total);
    m(nc+i,nc+j)+=cross;m(nc+j,nc+i)+=cross;
  }
  for(std::size_t a=0;a<nc;++a) for(std::size_t i=0;i<count;++i) m(nc+i,a)=m(a,nc+i);
  const S prefactor=2*me*me*e2*e2*mix.nz2/(3*pi*hbar*hbar*hbar);
  std::vector<S> mean(nc),relative(nc);
  for(std::size_t a=0;a<nc;++a) {
    for(std::size_t i=0;i<count;++i) mean[a]+=mix.n[i]*mix.z[i]*mix.z[i]/mix.nz2*velocity(i,a);
    relative[a]=velocity(count,a)-mean[a];
  }
  for(std::size_t i=0;i<count;++i) {
    const S weight=mix.n[i]*mix.z[i]*mix.z[i]/mix.nz2;
    for(std::size_t a=0;a<nc;++a) for(std::size_t b=0;b<nc;++b)
      m(a,b)+=prefactor*ei(0,0)*weight*(velocity(i,a)-mean[a])*(velocity(i,b)-mean[b]);
    m(nc+i,nc+i)+=1.2*prefactor*ei(0,0)*weight;
  }
  for(std::size_t a=0;a<nc;++a) {
    for(std::size_t b=0;b<nc;++b) m(a,b)+=prefactor*electron_collision(0,0)*relative[a]*relative[b];
    m(a,size-1)=m(size-1,a)=prefactor*(electron_collision(0,1)+electron_collision(1,0))/2*relative[a];
  }
  m(size-1,size-1)=prefactor*electron_collision(1,1);
  Matrix<S> g(nc+1,size),rhs(size,nc+1);
  for(std::size_t a=0;a<light;++a) g(a,a)=rho*mix.x[mix.independent[a]];
  if(bary)g(0,0)=rho*group_fraction[def.barycentric_group];
  else for(std::size_t a=0;a<groups;++a)g(light+a,light+a)=rho*group_fraction[a];
  for(std::size_t i=0;i<count;++i) g(nc,nc+i)=mix.n[i]*kb*T/result.energy_scale;
  g(nc,size-1)=mix.ne*kb*T/result.energy_scale;
  for(std::size_t i=0;i<size;++i) for(std::size_t a=0;a<=nc;++a) rhs(i,a)=g(a,i);
  const auto variables=solve(m,rhs,result.maximum_solve_backward_error);
  Matrix<S> mobility(nc+1,nc+1);
  for(std::size_t a=0;a<=nc;++a) for(std::size_t b=0;b<=a;++b) {
    S v=0;for(std::size_t i=0;i<size;++i) v+=(g(a,i)*variables(i,b)+g(b,i)*variables(i,a))*T/2;
    mobility(a,b)=mobility(b,a)=v;
  }
  Matrix<S> normalized(nc+1,nc+1);std::vector<S> scale(nc+1);
  for(std::size_t a=0;a<=nc;++a) {positive(mobility(a,a));scale[a]=sqrt(mobility(a,a));}
  for(std::size_t a=0;a<=nc;++a) for(std::size_t b=0;b<=nc;++b) normalized(a,b)=mobility(a,b)/scale[a]/scale[b];
  const auto chol=cholesky(normalized);
  core.light=light;core.energy_scale=result.energy_scale;core.conductivity=pow(result.energy_scale/T*scale[nc]*chol(nc,nc),2);
  core.mobility.assign(nc+1,std::vector<S>(nc+1));core.transport_enthalpy.assign(nc,S(0));
  for(std::size_t a=0;a<=nc;++a)for(std::size_t b=0;b<=nc;++b)core.mobility[a][b]=mobility(a,b);
  {Matrix<S> a(nc,nc),b(nc,1);
   for(std::size_t i=0;i<nc;++i) {b(i,0)=normalized(i,nc);for(std::size_t j=0;j<nc;++j) a(i,j)=normalized(i,j);}
   const auto h=solve(a,b,result.maximum_solve_backward_error);
   for(std::size_t i=0;i<nc;++i) core.transport_enthalpy[i]=result.energy_scale*scale[nc]/scale[i]*h(i,0);}
  core.maximum_solve_backward_error=result.maximum_solve_backward_error;
  return core;
}

namespace {
template<class S,std::size_t Species> BasicCollisionTransportResponse<Species> values(const Response<S,Species>& in) {
  BasicCollisionTransportResponse<Species> out;
  out.active_species=in.active_species;
  out.maximum_solve_backward_error=in.maximum_solve_backward_error;
  for(std::size_t i=0;i<=Species;++i) for(std::size_t j=0;j<=Species;++j) out.mobility[i][j]=value(in.mobility[i][j]);
  for(std::size_t i=0;i<Species;++i) out.transport_enthalpy[i]=value(in.transport_enthalpy[i]);
  out.conductivity=value(in.conductivity);out.energy_scale=value(in.energy_scale);
  out.eta=value(in.eta);out.electron_density=value(in.electron_density);out.b_thermal=value(in.b_thermal);
  return out;
}
std::array<Differential<6>,6> coordinates(double T,double rho,double X,double Y3,double Z,double last) {
  positive(T);positive(rho);positive(last);
  std::array<Differential<6>,6> out{T,rho,X,Y3,Z,last};
  for(std::size_t i=0;i<6;++i) out[i].d[i]=(i==0 || i==1 || i==5)?out[i].value:1.;
  // The positive reference population remains fixed by normalization. At an
  // absent species, only the derivatives within the current active set exist.
  for(std::size_t i=2;i<=4;++i) if(out[i].value==0) out[i].d[i]=0;
  return out;
}
using CollisionState=std::array<std::uint64_t,6>;
CollisionState state_bits(const std::array<double,6>& state) {
  return std::bit_cast<CollisionState>(state);
}
struct StateHash {
  std::size_t operator()(const CollisionState& state) const {
    std::size_t result=0;
    for(auto x:state)result^=std::hash<std::uint64_t>{}(x)+0x9e3779b9+(result<<6)+(result>>2);
    return result;
  }
};
template<class Result> struct CollisionCache {
  // Keeping the table alive prevents its address from being reused for a
  // different table. Each thread retains only its most recently used table.
  std::shared_ptr<const void> owner;
  std::unordered_map<CollisionState,Result,StateHash> states;
  void use(const std::shared_ptr<const void>& table) {
    if(owner!=table){states.clear();owner=table;}
  }
  void save(const CollisionState& state,const Result& result) {
    if(states.size()>=8192)states.clear();
    states.emplace(state,result);
  }
};
}
ScreenedCollisionTransport::ScreenedCollisionTransport(const std::string& path,ElectronPairs model)
    :data_(std::make_shared<Data>(path,model)) {}
void ScreenedCollisionTransport::check_domain(double T,double rho,double X,double Y3,double Z,double length) const {
  positive(T);positive(length);const Mixture<double> mix(rho,X,Y3,Z);
  const double target=mix.ne/(std::pow(2*me*kb*T,1.5)/(2*pi*pi*hbar*hbar*hbar));
  require(std::isfinite(target) && target>0,"electron density outside pair-table degeneracy range"); // v2: ends held, see eta()
  const double log_b=std::log(8*me*kb*T*length*length/(hbar*hbar));
  if(data_->pair_model==ElectronPairs::degenerate_limit) {
    const double eta=data_->eta(mix.ne,T);
    (void)eta; // v2: pair-table edges are held in pair(); no range stop here
  }
  require(std::isfinite(log_b),"electron pair query outside table");
  const double minimum_charge=X>0?1.:2.,maximum_charge=Z>0?28.:2.;
  const double low=std::log(minimum_charge*minimum_charge*e2/(kb*T*length))/std::log(10.);
  const double high=std::log(maximum_charge*maximum_charge*e2/(kb*T*length))/std::log(10.);
  require(low>=data_->base.x.front() && high<=data_->extension.x.back(),
      "full GS98 ion collision query outside table");
}
CollisionTransportResponse ScreenedCollisionTransport::eval(double T,double rho,double X,double Y3,double Z,double length) const {
  // Exact-state reuse only: no rounding, interpolation, or reuse across
  // tables. Keep scalar and differentiated evaluations separate so their
  // original floating-point results are preserved independently.
  thread_local CollisionCache<CollisionTransportResponse> cache;
  cache.use(data_);const auto state=state_bits({T,rho,X,Y3,Z,length});
  if(const auto found=cache.states.find(state);found!=cache.states.end())return found->second;
  const auto result=values(data_->evaluate(T,rho,X,Y3,Z,length));
  cache.save(state,result);return result;
}
CollisionTransportDerivatives ScreenedCollisionTransport::derivatives(double T,double rho,double X,double Y3,double Z,double length) const {
  thread_local CollisionCache<CollisionTransportDerivatives> cache;
  cache.use(data_);const auto state=state_bits({T,rho,X,Y3,Z,length});
  if(const auto found=cache.states.find(state);found!=cache.states.end())return found->second;
  const auto c=coordinates(T,rho,X,Y3,Z,length);
  const auto in=data_->evaluate(c[0],c[1],c[2],c[3],c[4],c[5]);
  CollisionTransportDerivatives out;out.value=values(in);out.defined={true,true,X>0,Y3>0,Z>0,true};
  for(std::size_t k=0;k<6;++k) {
    auto& d=out.partials[k];
    for(std::size_t i=0;i<3;++i) for(std::size_t j=0;j<3;++j) d.mobility[i][j]=in.mobility[i][j].d[k];
    for(std::size_t i=0;i<2;++i) d.transport_enthalpy[i]=in.transport_enthalpy[i].d[k];
    d.conductivity=in.conductivity.d[k];d.energy_scale=in.energy_scale.d[k];d.eta=in.eta.d[k];
    d.electron_density=in.electron_density.d[k];d.b_thermal=in.b_thermal.d[k];
  }
  cache.save(state,out);return out;
}
MetalGroupDefinition metal_group_definition(const MetalGroupSpec& spec,double Z,std::vector<double>& Zg) {
  // Pattern groups of GS98 elements (internal GS98 weights); each trace species is its own group drawing its mass
  // pattern-weighted from group trace_from, so total Z is preserved.
  MetalGroupDefinition def;Zg.clear();
  std::vector<int> owner(gs98_metals.size(),-1);
  for(std::size_t a=0;a<spec.groups.size();++a)for(auto k:spec.groups[a]){require(k<gs98_metals.size()&&owner[k]<0,"metal groups must partition GS98");owner[k]=int(a);}
  for(auto g:owner)require(g>=0,"metal groups must partition GS98");
  double trace_mass=0;for(const auto& t:spec.trace)trace_mass+=t[0];
  for(std::size_t a=0;a<spec.groups.size();++a){
    double fa=0;for(auto k:spec.groups[a])fa+=gs98_metals[k].fraction;
    std::vector<MetalGroupSpecies> sp;for(auto k:spec.groups[a])sp.push_back({gs98_metals[k].mass_number,gs98_metals[k].charge,gs98_metals[k].fraction/fa});
    def.groups.push_back(sp);Zg.push_back(Z*fa-(a==spec.trace_from?trace_mass:0.));
  }
  def.first_trace=spec.groups.size();
  for(const auto& t:spec.trace){def.groups.push_back({{t[1],t[2],1.}});Zg.push_back(t[0]);}
  def.direct_log10_strength=spec.direct_log10_strength;def.direct_log_moments=spec.direct_log_moments;
  def.omit_missing_trace_drag=spec.omit_missing_trace_drag;
  return def;
}
namespace {
MetalGroupResponse group_values(const GroupCore<double>& c,const std::vector<double>& Zg) {
  MetalGroupResponse out;out.light=c.light;out.omitted_trace_pairs=c.omitted_trace_pairs;out.direct_trace_pairs=c.direct_trace_pairs;
  out.maximum_trace_log10_strength=c.maximum_trace_log10_strength;out.energy_scale=c.energy_scale;out.conductivity=c.conductivity;
  out.mobility=c.mobility;out.transport_enthalpy=c.transport_enthalpy;out.group_fraction=Zg;out.maximum_solve_backward_error=c.maximum_solve_backward_error;
  return out;
}
}
MetalGroupResponse ScreenedCollisionTransport::metal_group_eval(double T,double rho,double X,double Y3,double Z,
    double length,const MetalGroupSpec& spec) const {
  std::vector<double> Zg;const auto def=metal_group_definition(spec,Z,Zg);
  return group_values(data_->group_core<double>(T,rho,X,Y3,Zg,length,def),Zg);
}
MetalGroupResponse ScreenedCollisionTransport::metal_groups_eval(double T,double rho,double X,double Y3,
    const std::vector<double>& Zg,double length,const MetalGroupDefinition& def) const {
  return group_values(data_->group_core<double>(T,rho,X,Y3,Zg,length,def),Zg);
}
MetalGroupDerivatives ScreenedCollisionTransport::metal_groups_derivatives(double T,double rho,double X,double Y3,
    const std::vector<double>& Zg,double length,const MetalGroupDefinition& def) const {
  constexpr std::size_t N=16;using D=Differential<N>;
  const std::size_t G=Zg.size();require(4+G+1<=N,"too many metal groups for the derivative type");
  // Coordinates: ln T, ln rho, X, Y3, Z_1..Z_G, ln length.
  auto var=[&](double v,std::size_t k,bool logarithmic){D x(v);x.d[k]=logarithmic?v:1.;return x;};
  std::vector<D> zg;for(std::size_t a=0;a<G;++a)zg.push_back(var(Zg[a],4+a,false));
  D x=var(X,2,false),y=var(Y3,3,false);if(X==0)x.d[2]=0;if(Y3==0)y.d[3]=0;
  const auto c=data_->group_core<D>(var(T,0,true),var(rho,1,true),x,y,zg,var(length,4+G,true),def);
  MetalGroupDerivatives out;GroupCore<double> v;
  v.light=c.light;v.omitted_trace_pairs=c.omitted_trace_pairs;v.direct_trace_pairs=c.direct_trace_pairs;
  v.maximum_trace_log10_strength=c.maximum_trace_log10_strength;v.maximum_solve_backward_error=c.maximum_solve_backward_error;
  v.energy_scale=c.energy_scale.value;v.conductivity=c.conductivity.value;
  const std::size_t n=c.mobility.size();v.mobility.assign(n,std::vector<double>(n));v.transport_enthalpy.assign(n-1,0.);
  for(std::size_t a=0;a<n;++a)for(std::size_t b=0;b<n;++b)v.mobility[a][b]=c.mobility[a][b].value;
  for(std::size_t a=0;a+1<n;++a)v.transport_enthalpy[a]=c.transport_enthalpy[a].value;
  out.value=group_values(v,Zg);
  const std::size_t K=4+G+1;out.partials.resize(K);
  for(std::size_t k=0;k<K;++k){auto& p=out.partials[k];p.mobility.assign(n,std::vector<double>(n));p.transport_enthalpy.assign(n-1,0.);
    for(std::size_t a=0;a<n;++a)for(std::size_t b=0;b<n;++b)p.mobility[a][b]=c.mobility[a][b].d[k];
    for(std::size_t a=0;a+1<n;++a)p.transport_enthalpy[a]=c.transport_enthalpy[a].d[k];
    p.conductivity=c.conductivity.d[k];p.energy_scale=c.energy_scale.d[k];}
  return out;
}
BulkMetalCollisionResponse ScreenedCollisionTransport::bulk_metal_eval(double T,double rho,
    double X,double Y3,double Z,double length) const {
  thread_local CollisionCache<BulkMetalCollisionResponse> cache;
  cache.use(data_);const auto state=state_bits({T,rho,X,Y3,Z,length});
  if(const auto found=cache.states.find(state);found!=cache.states.end())return found->second;
  const auto result=values(data_->evaluate<true>(T,rho,X,Y3,Z,length));
  cache.save(state,result);return result;
}
BulkMetalCollisionDerivatives ScreenedCollisionTransport::bulk_metal_derivatives(double T,double rho,
    double X,double Y3,double Z,double length) const {
  thread_local CollisionCache<BulkMetalCollisionDerivatives> cache;
  cache.use(data_);const auto state=state_bits({T,rho,X,Y3,Z,length});
  if(const auto found=cache.states.find(state);found!=cache.states.end())return found->second;
  const auto c=coordinates(T,rho,X,Y3,Z,length);
  const auto in=data_->evaluate<true>(c[0],c[1],c[2],c[3],c[4],c[5]);
  BulkMetalCollisionDerivatives out;out.value=values(in);out.defined={true,true,X>0,Y3>0,Z>0,true};
  for(std::size_t k=0;k<6;++k) {
    auto& d=out.partials[k];
    for(std::size_t i=0;i<4;++i)for(std::size_t j=0;j<4;++j)d.mobility[i][j]=in.mobility[i][j].d[k];
    for(std::size_t i=0;i<3;++i)d.transport_enthalpy[i]=in.transport_enthalpy[i].d[k];
    d.conductivity=in.conductivity.d[k];d.energy_scale=in.energy_scale.d[k];d.eta=in.eta.d[k];
    d.electron_density=in.electron_density.d[k];d.b_thermal=in.b_thermal.d[k];
  }
  cache.save(state,out);return out;
}
double ScreenedCollisionTransport::screening_length(double T,double rho,double X,double Y3,double Z,double stiffness,bool include_ions) {
  return screened_length(T,rho,X,Y3,Z,stiffness,include_ions);
}
namespace {
struct GroupIon{double n,z;std::vector<double> dn;};
std::vector<GroupIon> group_ions(double rho,double X,double Y3,const std::vector<double>& Zg,const MetalGroupDefinition& def) {
  const std::size_t G=def.groups.size(),V=2+G;
  require(Zg.size()==G&&G>0,"group screening: fractions do not match the definition");
  double Z=0;for(double z:Zg){require(std::isfinite(z)&&z>0,"group screening: group fractions must be positive");Z+=z;}
  const double Y4=1-X-Y3-Z;require(X>=0&&Y3>=0&&Y4>0,"group screening: invalid light-element fractions");
  std::vector<GroupIon> out;const double f=rho/mu;
  auto add=[&](double x,double A,double charge,std::vector<double> m){
    GroupIon g{f*x/A,charge,{}};for(double& v:m)v*=f/A;g.dn=std::move(m);out.push_back(std::move(g));};
  if(X>0){std::vector<double> m(V,0.);m[0]=1;add(X,1,1,m);}
  if(Y3>0){std::vector<double> m(V,0.);m[1]=1;add(Y3,3,2,m);}
  add(Y4,4,2,std::vector<double>(V,-1.));
  for(std::size_t a=0;a<G;++a)for(const auto& sp:def.groups[a]){std::vector<double> m(V,0.);m[2+a]=sp.weight;
    add(Zg[a]*sp.weight,sp.mass_number,sp.charge,m);}
  return out;
}
} // namespace
double ScreenedCollisionTransport::group_electron_density(double rho,double X,double Y3,const std::vector<double>& Zg,
    const MetalGroupDefinition& def) {
  double ne=0;for(const auto& i:group_ions(rho,X,Y3,Zg,def))ne+=i.n*i.z;return ne;
}
ScreenedCollisionTransport::GroupScreening ScreenedCollisionTransport::group_screening(double T,double rho,double X,double Y3,
    const std::vector<double>& Zg,const MetalGroupDefinition& def,double stiffness,bool include_ions) {
  require(std::isfinite(T)&&T>0&&std::isfinite(stiffness)&&stiffness>0,"group screening: invalid temperature or stiffness");
  const auto ions=group_ions(rho,X,Y3,Zg,def);const std::size_t V=2+def.groups.size();
  double ne=0;std::vector<double> dne(V,0.);
  for(const auto& i:ions){ne+=i.n*i.z;for(std::size_t v=0;v<V;++v)dne[v]+=i.dn[v]*i.z;}
  require(ne>0,"group screening: no electrons");
  // Same expression as the pattern screened_length.
  double inv=4*pi*e2*ne/stiffness;std::vector<double> dinv(V);for(std::size_t v=0;v<V;++v)dinv[v]=4*pi*e2*dne[v]/stiffness;
  const double electron=inv;
  if(include_ions)for(const auto& i:ions){if(i.n==0)continue;
    const double radius=std::cbrt(3*i.z/(4*pi*ne)),gamma=i.z*i.z*e2/(radius*kb*T),q=4*pi*e2*i.z*i.z/(kb*T);
    inv+=q*i.n/(1+3*gamma);
    for(std::size_t v=0;v<V;++v){const double dgamma=gamma/3*dne[v]/ne;
      dinv[v]+=q*(i.dn[v]/(1+3*gamma)-i.n*3*dgamma/((1+3*gamma)*(1+3*gamma)));}}
  require(std::isfinite(inv)&&inv>0,"group screening: invalid inverse length");
  GroupScreening out;out.length=1/std::sqrt(inv);out.electron_density=ne;out.ln_stiffness=.5*electron/inv;
  out.partials.resize(V);for(std::size_t v=0;v<V;++v)out.partials[v]=-.5*dinv[v]/inv;out.dne=dne;
  return out;
}
CollisionScreeningDerivatives ScreenedCollisionTransport::screening_derivatives(double T,double rho,double X,double Y3,double Z,double stiffness,bool include_ions) {
  const auto c=coordinates(T,rho,X,Y3,Z,stiffness);
  const auto in=screened_length(c[0],c[1],c[2],c[3],c[4],c[5],include_ions);
  return {in.value,in.d,{true,true,X>0,Y3>0,Z>0,true}};
}

struct CollisionTaylorCache::Slot {
  std::mutex mutex;
  bool valid{};
  std::shared_ptr<const ScreenedCollisionTransport::Data> owner;
  std::array<double,6> anchor{};
  BulkMetalCollisionDerivatives exact;
};
CollisionTaylorCache::CollisionTaylorCache(double radius,std::size_t faces,bool verify)
    :radius_(radius),faces_(faces),verify_(verify),slots_(std::make_unique<Slot[]>(faces)) {
  require(std::isfinite(radius) && radius>0 && radius<=.01,"collision Taylor radius must lie in (0,0.01]");
  require(faces>0,"collision reuse requires at least one face");
}
CollisionTaylorCache::~CollisionTaylorCache()=default;
CollisionTaylorCache::Statistics CollisionTaylorCache::statistics() const {
  std::lock_guard lock(worst_mutex_);
  return {hits_.load(),misses_.load(),verified_.load(),worst_};
}
namespace {
bool positive_response(const BulkMetalCollisionResponse& v) {
  for(double x:{v.conductivity,v.energy_scale,v.electron_density,v.b_thermal})
    if(!(std::isfinite(x) && x>0))return false;
  if(!std::isfinite(v.eta))return false;
  for(double x:v.transport_enthalpy)if(!std::isfinite(x))return false;
  // Positive definiteness on the active mass/heat subspace preserves
  // nonnegative dissipation. Normalize to avoid mixing coefficient scales.
  std::array<std::size_t,4> index{};std::size_t n=0;
  for(std::size_t i=0;i<3;++i)if(v.active_species[i])index[n++]=i;
  index[n++]=3;
  std::array<double,4> scale{};std::array<std::array<double,4>,4> lower{};
  for(std::size_t i=0;i<n;++i) {
    const double diagonal=v.mobility[index[i]][index[i]];
    if(!(std::isfinite(diagonal) && diagonal>0))return false;
    scale[i]=std::sqrt(diagonal);
    for(std::size_t j=0;j<=i;++j) {
      double x=v.mobility[index[i]][index[j]]/scale[i]/scale[j];
      for(std::size_t k=0;k<j;++k)x-=lower[i][k]*lower[j][k];
      if(!std::isfinite(x) || (i==j && x<=0))return false;
      lower[i][j]=i==j?std::sqrt(x):x/lower[j][j];
    }
  }
  return true;
}
template<std::size_t S> void shift(BasicCollisionTransportResponse<S>& v,const BasicCollisionTransportPartial<S>& p,double d) {
  for(std::size_t i=0;i<=S;++i)for(std::size_t j=0;j<=S;++j)v.mobility[i][j]+=p.mobility[i][j]*d;
  for(std::size_t i=0;i<S;++i)v.transport_enthalpy[i]+=p.transport_enthalpy[i]*d;
  v.conductivity+=p.conductivity*d;v.energy_scale+=p.energy_scale*d;v.eta+=p.eta*d;
  v.electron_density+=p.electron_density*d;v.b_thermal+=p.b_thermal*d;
}
// Largest error relative to the scale of each coefficient group.
double relative_difference(const BulkMetalCollisionResponse& a,const BulkMetalCollisionResponse& b) {
  double m=0,dm=0;
  for(std::size_t i=0;i<4;++i)for(std::size_t j=0;j<4;++j){m=std::max(m,std::abs(b.mobility[i][j]));dm=std::max(dm,std::abs(a.mobility[i][j]-b.mobility[i][j]));}
  double e=m>0?dm/m:0,h=0,dh=0;
  for(std::size_t i=0;i<3;++i){h=std::max(h,std::abs(b.transport_enthalpy[i]));dh=std::max(dh,std::abs(a.transport_enthalpy[i]-b.transport_enthalpy[i]));}
  if(h>0)e=std::max(e,dh/h);
  if(b.conductivity!=0)e=std::max(e,std::abs(a.conductivity/b.conductivity-1));
  return e;
}
} // namespace
BulkMetalCollisionDerivatives CollisionTaylorCache::lookup(const ScreenedCollisionTransport& collision,
    std::size_t face,const std::array<double,6>& x,double T,double rho,double X,double Y3,double Z,double length) const {
  collision.check_domain(T,rho,X,Y3,Z,length);
  if(face>=faces_) {misses_.fetch_add(1,std::memory_order_relaxed);return collision.bulk_metal_derivatives(T,rho,X,Y3,Z,length);}
  auto& slot=slots_[face];
  std::unique_lock lock(slot.mutex);
  if(slot.valid && slot.owner==collision.data_) {
    bool inside=true;std::array<double,6> d{};
    for(std::size_t k=0;k<6 && inside;++k) {
      d[k]=x[k]-slot.anchor[k];
      inside=std::abs(d[k])<=radius_ && (d[k]==0 || slot.exact.defined[k]);
      if(k>=2 && k<=4)
        inside=inside && (x[k]>0)==(slot.anchor[k]>0) && std::abs(d[k])<=.01*slot.anchor[k];
    }
    const double helium=1-slot.anchor[2]-slot.anchor[3]-slot.anchor[4];
    inside=inside && std::abs(d[2]+d[3]+d[4])<=.01*helium;
    if(inside) {
      auto out=slot.exact;
      for(std::size_t k=0;k<6;++k)if(d[k]!=0)shift(out.value,slot.exact.partials[k],d[k]);
      if(positive_response(out.value)) {
        lock.unlock();
        hits_.fetch_add(1,std::memory_order_relaxed);
        if(verify_) {
          const auto exact=collision.bulk_metal_derivatives(T,rho,X,Y3,Z,length);
          const double e=relative_difference(out.value,exact.value);
          verified_.fetch_add(1,std::memory_order_relaxed);
          std::lock_guard w(worst_mutex_);worst_=std::max(worst_,e);
        }
        return out;
      }
    }
  }
  slot.exact=collision.bulk_metal_derivatives(T,rho,X,Y3,Z,length);
  slot.anchor=x;slot.owner=collision.data_;slot.valid=true;
  misses_.fetch_add(1,std::memory_order_relaxed);
  return slot.exact;
}
BulkMetalCollisionDerivatives CollisionTaylorCache::derivatives(const ScreenedCollisionTransport& collision,
    std::size_t face,double T,double rho,double X,double Y3,double Z,double length) const {
  return lookup(collision,face,{std::log(T),std::log(rho),X,Y3,Z,std::log(length)},T,rho,X,Y3,Z,length);
}
BulkMetalCollisionResponse CollisionTaylorCache::value(const ScreenedCollisionTransport& collision,
    std::size_t face,double T,double rho,double X,double Y3,double Z,double length) const {
  return lookup(collision,face,{std::log(T),std::log(rho),X,Y3,Z,std::log(length)},T,rho,X,Y3,Z,length).value;
}
} // namespace ember

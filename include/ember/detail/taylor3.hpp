#pragma once
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace ember::detail {
// Taylor coefficients through total degree three, divided by multi-index
// factorials. Used for an implicit thermodynamic potential, whose pressure,
// heat and composition responses must all differentiate the same function.
template<std::size_t N> struct Taylor3 {
  static constexpr std::size_t count=(N+1)*(N+2)*(N+3)/6;
  static constexpr std::size_t codes=std::size_t(1)<<(2*N);
  using Powers=std::array<unsigned,N>;
  struct Layout {
    std::array<Powers,count> powers{};
    std::array<int,codes> lookup{};
    std::array<unsigned,count> degree{},code{};
    constexpr Layout() {
      lookup.fill(-1);std::size_t index=0;
      for(unsigned order=0;order<=3;++order)for(unsigned encoded=0;encoded<codes;++encoded) {
        Powers p{};unsigned d=0;
        for(std::size_t i=0;i<N;++i){p[i]=(encoded>>(2*i))&3;d+=p[i];}
        if(d==order){powers[index]=p;degree[index]=d;code[index]=encoded;lookup[encoded]=static_cast<int>(index++);}
      }
    }
  };
  inline static constexpr Layout layout{};
  struct Products {
    struct Term {unsigned a,b,out;};
    // Number of ordered pairs of multi-indices whose total degree is <=3.
    std::array<Term,(2*N+1)*(2*N+2)*(2*N+3)/6> terms{};
    constexpr Products(){
      std::size_t next=0;
      for(unsigned i=0;i<count;++i)for(unsigned j=0;j<count;++j)
        if(layout.degree[i]+layout.degree[j]<=3)
          terms[next++]={i,j,static_cast<unsigned>(layout.lookup[layout.code[i]+layout.code[j]])};
    }
  };
  inline static constexpr Products products{};
  // Division by forward substitution: b*q=a, solved for q in increasing degree.
  // Each output uses only lower-degree q coefficients; same series as before.
  struct Quotients {
    struct Term {unsigned b,q;};
    std::array<Term,(2*N+1)*(2*N+2)*(2*N+3)/6> terms{};
    std::array<unsigned,count+1> offset{};
    constexpr Quotients() {
      std::size_t next=0;
      for(unsigned k=0;k<count;++k) {
        offset[k]=static_cast<unsigned>(next);
        for(const auto& t:products.terms)if(t.out==k && t.a!=0)terms[next++]={t.a,t.b};
      }
      offset[count]=static_cast<unsigned>(next);
    }
  };
  inline static constexpr Quotients quotients{};
  std::array<double,count> c{};
  Taylor3()=default;
  Taylor3(double x){c[0]=x;}
  double value()const{return c[0];}
  static Taylor3 variable(double value,std::size_t index) {
    Taylor3 x(value);x.c[layout.lookup[std::size_t(1)<<(2*index)]]=1;return x;
  }
  double derivative(Powers p)const {
    unsigned degree=0,code=0,factor=1;
    for(std::size_t i=0;i<N;++i){degree+=p[i];code+=p[i]<<(2*i);if(p[i]==2)factor*=2;if(p[i]==3)factor*=6;}
    if(degree>3)throw std::invalid_argument("Taylor derivative exceeds total degree three");
    return c[layout.lookup[code]]*factor;
  }
  friend Taylor3 operator+(const Taylor3& a,const Taylor3& b){Taylor3 v;for(std::size_t i=0;i<count;++i)v.c[i]=a.c[i]+b.c[i];return v;}
  friend Taylor3 operator+(const Taylor3& a,double b){auto v=a;v.c[0]+=b;return v;}
  friend Taylor3 operator+(double a,const Taylor3& b){return b+a;}
  friend Taylor3 operator-(const Taylor3& a,const Taylor3& b){Taylor3 v;for(std::size_t i=0;i<count;++i)v.c[i]=a.c[i]-b.c[i];return v;}
  friend Taylor3 operator-(const Taylor3& a,double b){auto v=a;v.c[0]-=b;return v;}
  friend Taylor3 operator-(double a,const Taylor3& b){return -b+a;}
  friend Taylor3 operator-(const Taylor3& a){return Taylor3(0)-a;}
  friend Taylor3 operator*(const Taylor3& a,const Taylor3& b){
    Taylor3 v;
    for(const auto term:products.terms)v.c[term.out]+=a.c[term.a]*b.c[term.b];
    return v;
  }
  friend Taylor3 operator*(const Taylor3& a,double b){Taylor3 v;for(std::size_t i=0;i<count;++i)v.c[i]=a.c[i]*b;return v;}
  friend Taylor3 operator*(double a,const Taylor3& b){return b*a;}
  friend Taylor3 operator/(const Taylor3& a,const Taylor3& b){
    if(b.value()==0)throw std::domain_error("Taylor division by zero");
    const double inverse=1/b.value();Taylor3 q;
    for(std::size_t k=0;k<count;++k) {
      double sum=a.c[k];
      for(unsigned t=quotients.offset[k];t<quotients.offset[k+1];++t)
        sum-=b.c[quotients.terms[t].b]*q.c[quotients.terms[t].q];
      // Retain finite ratios when a subnormal divisor has no finite reciprocal.
      q.c[k]=std::isfinite(inverse)?sum*inverse:sum/b.value();
    }
    return q;
  }
  friend Taylor3 operator/(const Taylor3& a,double b){Taylor3 v;for(std::size_t i=0;i<count;++i)v.c[i]=a.c[i]/b;return v;}
};
// Compose a scalar function with a cubic Taylor expansion directly. Only
// first-order times second-order terms can contribute to the cubic chain
// rule; products containing the zero constant term are unnecessary.
template<std::size_t N> struct UnaryTerms {
  using J=Taylor3<N>;
  struct Pair {unsigned a,b,out;double factor;};
  struct Triple {unsigned a,b,c,out;double factor;};
  std::array<Pair,N*(N+1)/2> quadratic{};
  std::array<Pair,N*N*(N+1)/2> mixed{};
  std::array<Triple,N*(N+1)*(N+2)/6> cubic{};
  constexpr UnaryTerms() {
    std::size_t q=0,m=0,t=0;
    for(unsigned i=0;i<N;++i) {
      const unsigned ci=1u<<(2*i),ii=static_cast<unsigned>(J::layout.lookup[ci]);
      for(unsigned j=i;j<N;++j) {
        const unsigned cj=1u<<(2*j),jj=static_cast<unsigned>(J::layout.lookup[cj]);
        quadratic[q++]={ii,jj,static_cast<unsigned>(J::layout.lookup[ci+cj]),i==j?.5:1.};
        for(unsigned k=j;k<N;++k) {
          const unsigned ck=1u<<(2*k),kk=static_cast<unsigned>(J::layout.lookup[ck]);
          cubic[t++]={ii,jj,kk,static_cast<unsigned>(J::layout.lookup[ci+cj+ck]),
              i==k?1./6:(i==j||j==k?.5:1.)};
        }
      }
      for(unsigned j=0;j<N;++j)for(unsigned k=j;k<N;++k) {
        const unsigned cjk=(1u<<(2*j))+(1u<<(2*k));
        mixed[m++]={ii,static_cast<unsigned>(J::layout.lookup[cjk]),
            static_cast<unsigned>(J::layout.lookup[ci+cjk]),1.};
      }
    }
  }
};
// f0..f3 are scalar derivatives at the expansion point. The constant
// coefficient of h is ignored; its higher coefficients describe the change.
template<std::size_t N> Taylor3<N> unary_compose(const Taylor3<N>& h,double f0,double f1,double f2,double f3) {
  static constexpr UnaryTerms<N> terms{};
  Taylor3<N> out(f0);
  for(std::size_t k=1;k<h.count;++k)out.c[k]=f1*h.c[k];
  for(const auto t:terms.quadratic)out.c[t.out]+=(f2*t.factor)*h.c[t.a]*h.c[t.b];
  for(const auto t:terms.mixed)out.c[t.out]+=f2*h.c[t.a]*h.c[t.b];
  for(const auto t:terms.cubic)out.c[t.out]+=(f3*t.factor)*h.c[t.a]*h.c[t.b]*h.c[t.c];
  return out;
}
template<std::size_t N>Taylor3<N> exp(const Taylor3<N>& a){
  return std::exp(a.value())*unary_compose(a,1.,1.,1.,1.);
}
template<std::size_t N>Taylor3<N> log(const Taylor3<N>& a){
  if(a.value()<=0)throw std::domain_error("Taylor logarithm of nonpositive value");
  const auto h=a/a.value();
  return unary_compose(h,std::log(a.value()),1.,-1.,2.);
}
template<std::size_t N>Taylor3<N> sqrt(const Taylor3<N>& a) {
  if(a.value()<=0)throw std::domain_error("Taylor square root of nonpositive value");
  const auto h=a/a.value();
  return std::sqrt(a.value())*unary_compose(h,1.,.5,-.25,.375);
}
template<std::size_t N>Taylor3<N> log1p(const Taylor3<N>& a) {
  if(a.value()<=-1)throw std::domain_error("Taylor log1p outside its domain");
  const auto h=a/(1+a.value());
  return unary_compose(h,std::log1p(a.value()),1.,-1.,2.);
}
template<std::size_t N>Taylor3<N> atan(const Taylor3<N>& a) {
  const double x=a.value(),den=1+x*x;
  return unary_compose(a,std::atan(x),1/den,-2*x/(den*den),(6*x*x-2)/(den*den*den));
}

} // namespace ember::detail

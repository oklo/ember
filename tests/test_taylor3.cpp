#include "ember/detail/taylor3.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>

using ember::detail::Taylor3;

template<std::size_t N> bool division() {
  std::mt19937 random(17);
  std::uniform_real_distribution<double> uniform(-.1,.1);
  double worst=0;
  for(unsigned trial=0;trial<100;++trial) {
    Taylor3<N> denominator, expected;
    for(auto& x:denominator.c)x=uniform(random);
    for(auto& x:expected.c)x=uniform(random);
    denominator.c[0]=(trial%2?-1:1)*(1+std::abs(denominator.c[0]));
    const auto recovered=(denominator*expected)/denominator;
    for(std::size_t k=0;k<expected.count;++k)
      worst=std::max(worst,std::abs(recovered.c[k]-expected.c[k]));
  }
  // Independent power-series identity: 1/(1+x+y) through degree three.
  if constexpr(N>=2) {
    const auto x=Taylor3<N>::variable(0,0),y=Taylor3<N>::variable(0,1);
    const auto inverse=Taylor3<N>(1)/(1+x+y);
    for(std::size_t k=0;k<inverse.count;++k) {
      const auto p=inverse.layout.powers[k];
      unsigned rest=0;for(std::size_t j=2;j<N;++j)rest+=p[j];
      const unsigned n=p[0]+p[1];
      constexpr unsigned factorial[]{1,1,2,6};
      const double coefficient=rest?0:double(factorial[n])/(factorial[p[0]]*factorial[p[1]])*(n%2?-1:1);
      worst=std::max(worst,std::abs(inverse.c[k]-coefficient));
    }
  }
  const double tiny=std::numeric_limits<double>::denorm_min()*16;
  const auto tiny_ratio=Taylor3<N>(tiny)/Taylor3<N>(tiny);
  bool zero_rejected=false;
  try{(void)(Taylor3<N>(1)/Taylor3<N>(0));}catch(const std::domain_error&){zero_rejected=true;}
  const bool good=worst<2e-14 && tiny_ratio.value()==1 && zero_rejected;
  std::cout<<(good?"PASS":"FAIL")<<" Taylor division N="<<N<<" error="<<worst<<'\n';
  return good;
}
// Compare every coefficient with the independent polynomial identity,
// including nonlinear input jets and all repeated/mixed third derivatives.
template<std::size_t N> bool composition(){
 using namespace ember::detail;
 std::mt19937 gen(77);std::uniform_real_distribution<double> dist(-.25,.25);double worst=0;
 for(int trial=0;trial<500;++trial){
  Taylor3<N>a;for(auto& v:a.c)v=dist(gen);a.c[0]=std::exp(12*dist(gen));
  auto h=a;h.c[0]=0;auto h2=h*h;
  auto rel=a/a.value();rel.c[0]=0;auto r2=rel*rel;
  auto h1=a/(1+a.value());h1.c[0]=0;auto h12=h1*h1;
  double x=a.value(),den=1+x*x;
  std::array<Taylor3<N>,5> exact{
    std::exp(x)*(Taylor3<N>(1)+h+h2/2+h2*h/6),
    Taylor3<N>(std::log(x))+rel-r2/2+r2*rel/3,
    std::sqrt(x)*(Taylor3<N>(1)+rel/2-r2/8+r2*rel/16),
    Taylor3<N>(std::log1p(x))+h1-h12/2+h12*h1/3,
    Taylor3<N>(std::atan(x))+h/den-x*h2/(den*den)+(x*x-1./3)*h2*h/(den*den*den)};
  std::array<Taylor3<N>,5> actual{exp(a),log(a),sqrt(a),log1p(a),atan(a)};
  for(int f=0;f<5;++f)for(std::size_t k=0;k<a.count;++k)worst=std::max(worst,std::abs(actual[f].c[k]-exact[f].c[k])/(1+std::abs(exact[f].c[k])));
 }
 const bool good=worst<5e-13;
 std::cout<<(good?"PASS":"FAIL")<<" Taylor scalar composition N="<<N<<" error="<<worst<<'\n';return good;
}
int main() {
  const bool a=division<0>(),b=division<1>(),c=division<2>(),d=division<5>();
  const bool e=composition<0>(),f=composition<1>(),g=composition<2>(),h=composition<5>();
  return a&&b&&c&&d&&e&&f&&g&&h?0:1;
}

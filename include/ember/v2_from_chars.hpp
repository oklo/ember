#pragma once
// v2: std::from_chars for floating point needs a newer macOS than the 2012 laptop runs.
// Builds that define EMBER_V2_STRTOD (the Intel cross-build) parse floating-point numbers with strtod
// in the C locale; every other build calls std::from_chars unchanged.
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <system_error>
#include <type_traits>
namespace ember::v2 {
template<class Number> std::from_chars_result from_chars(const char* first,const char* last,Number& value) {
#if defined(EMBER_V2_STRTOD)
  if constexpr(std::is_floating_point_v<Number>) {
    char token[96];std::size_t n=0;
    while(first+n!=last && n+1<sizeof(token) && std::strchr("0123456789+-.eE",first[n]) && first[n]!='\0') {
      token[n]=first[n];++n;
    }
    token[n]='\0';
    if(n==0 || token[0]=='+')return {first,std::errc::invalid_argument};
    char* end=nullptr;const double parsed=std::strtod(token,&end);
    if(end==token)return {first,std::errc::invalid_argument};
    if(std::isinf(parsed))return {first+(end-token),std::errc::result_out_of_range};
    value=static_cast<Number>(parsed);
    return {first+(end-token),std::errc{}};
  } else {
    return std::from_chars(first,last,value);
  }
#else
  return std::from_chars(first,last,value);
#endif
}
} // namespace ember::v2

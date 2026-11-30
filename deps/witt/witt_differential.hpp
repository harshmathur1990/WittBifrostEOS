// Two-direction forward automatic differentiation for the upstream Wittmann scalar implementation.
#include <cmath>
#include <utility>
struct WittDifferential {
    double value, dt, dp;
    constexpr WittDifferential(double v=0,double t=0,double p=0):value(v),dt(t),dp(p){}
    WittDifferential operator-()const{return {-value,-dt,-dp};}
    WittDifferential& operator+=(WittDifferential b);
    WittDifferential& operator-=(WittDifferential b);
    WittDifferential& operator*=(WittDifferential b);
    WittDifferential& operator/=(WittDifferential b);
};
inline WittDifferential operator+(WittDifferential a,WittDifferential b){return {a.value+b.value,a.dt+b.dt,a.dp+b.dp};}
inline WittDifferential operator-(WittDifferential a,WittDifferential b){return a+(-b);}
inline WittDifferential operator*(WittDifferential a,WittDifferential b){return {a.value*b.value,a.dt*b.value+a.value*b.dt,a.dp*b.value+a.value*b.dp};}
inline WittDifferential operator/(WittDifferential a,WittDifferential b){double q=a.value/b.value;return {q,(a.dt-q*b.dt)/b.value,(a.dp-q*b.dp)/b.value};}
inline WittDifferential& WittDifferential::operator+=(WittDifferential b){return *this=*this+b;}
inline WittDifferential& WittDifferential::operator-=(WittDifferential b){return *this=*this-b;}
inline WittDifferential& WittDifferential::operator*=(WittDifferential b){return *this=*this*b;}
inline WittDifferential& WittDifferential::operator/=(WittDifferential b){return *this=*this/b;}
inline bool operator<(WittDifferential a,WittDifferential b){return a.value<b.value;}
inline bool operator>(WittDifferential a,WittDifferential b){return a.value>b.value;}
inline bool operator<=(WittDifferential a,WittDifferential b){return a.value<=b.value;}
inline bool operator>=(WittDifferential a,WittDifferential b){return a.value>=b.value;}
inline bool operator==(WittDifferential a,WittDifferential b){return a.value==b.value;}
inline WittDifferential witt_ad_exp(WittDifferential a){double e=std::exp(a.value);return {e,e*a.dt,e*a.dp};}
inline WittDifferential witt_ad_log(WittDifferential a){return {std::log(a.value),a.dt/a.value,a.dp/a.value};}
inline WittDifferential witt_ad_log10(WittDifferential a){return witt_ad_log(a)/std::log(10.0);}
inline WittDifferential witt_ad_abs(WittDifferential a){return a.value<0 ? -a:a;}
inline WittDifferential witt_ad_sqrt(WittDifferential a){double s=std::sqrt(a.value);return {s,a.dt/(2*s),a.dp/(2*s)};}
inline WittDifferential witt_ad_pow(WittDifferential a,WittDifferential b){return witt_ad_exp(b*witt_ad_log(a));}
inline bool witt_ad_isfinite(WittDifferential a){return std::isfinite(a.value)&&std::isfinite(a.dt)&&std::isfinite(a.dp);}

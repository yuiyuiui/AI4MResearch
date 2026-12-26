// Closed binary64 intervals. Requires IEEE round-to-nearest, no fast math or FP contraction.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cfenv>
#include <limits>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Assertions and strict floating point are required
#endif
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
struct ArithCheck {
    ArithCheck(){
        assert(std::fegetround()==FE_TONEAREST);
        volatile double a=0x1p-1022;
        assert(a*.5>0 && (a*.5)*2==a);
    }
};
static ArithCheck check_arithmetic;
using std::abs;
using std::min;
using std::max;
using std::vector;
constexpr double INF=__builtin_inf(), pi=3.141592653589793;
inline double up(double a){
    if(!std::isfinite(a))return a;
    if(a==0)return 0x1p-1074;
    uint64_t i; memcpy(&i,&a,8); i+=a>0?1:-1; memcpy(&a,&i,8); return a;
}
inline double dn(double a){return -up(-a);}
struct I{
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double x,double y):l(x),h(y){assert(!std::isnan(x)&&!std::isnan(y));}
    double width()const{return up(h-l);}
    double mid()const{return (l+h)*.5;}
    double mag()const{return max(abs(l),abs(h));}
    double mig()const{return max(0.,max(l,-h));}
};
inline I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
inline I meet(I a,I b){return {max(a.l,b.l),min(a.h,b.h)};}
inline I sym(double x){return {-x,x};}
inline I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator*(I a,I b){
    double c=a.l*b.l,d=a.l*b.h,e=a.h*b.l,f=a.h*b.h;
    return {dn(min(min(c,d),min(e,f))),up(max(max(c,d),max(e,f)))};
}
inline I operator*(double a,I b){return a>0?I(dn(a*b.l),up(a*b.h)):I(dn(a*b.h),up(a*b.l));}
inline I operator*(I b,double a){return a*b;}
inline I inv(I a){assert(a.l>0);return {dn(1/a.h),up(1/a.l)};}
inline I operator/(I a,I b){return a*inv(b);}
inline I sq(I x){return {max(0.,dn(x.mig()*x.mig())),up(x.mag()*x.mag())};}
inline I root(I x){return {max(0.,dn(sqrt(max(0.,x.l)))),up(sqrt(max(0.,x.h)))};}
inline I ab(I x){return {x.mig(),x.mag()};}
inline I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
inline double lg(double x){
    // x in [2^-500,2^500], atanh series, z reduced to at most 0.172.
    assert(x>0x1p-500 && x<0x1p500);
    int k;double m=std::frexp(x,&k);
    if(m<.7071067811865476){m*=2;--k;}
    double z=(m-1)/(m+1),w=z*z,u=1./19;
    for(int j=17;j>=1;j-=2)u=1./j+w*u;
    return 2*z*u+k*.69314718055994530942;
}
inline I logb(I x){
    return {x.l>0?dn(lg(x.l)-2.e-13):-INF,up(lg(x.h)+2.e-13)};
}
inline double at(double x,double y){
    // first-quadrant atan2(x,y)
    assert(x>=0&&y>=0);
    if(x==0)return 0;
    double z=min(x,y)/max(x,y);
    bool b=z>.414213562373095;
    if(b)z=(z-1)/(z+1);
    double w=z*z,u=1./35;
    for(int j=33;j>=1;j-=2)u=1./j-w*u;
    double f=z*u+(b?pi/4:0);
    return x>y?pi/2-f:f;
}
inline double at2(double x,double y){return y>=0?at(x,y):pi-at(x,-y);}
inline I aa(I x,I y){
    assert(x.l>=0);
    double l=dn(at2(y.h>=0?x.l:x.h,y.h)-5.e-14);
    double h=up(at2(y.l>=0?x.h:x.l,y.l)+5.e-14);
    if(y.l<=0&&x.l==0)h=3.141592653589794;
    return {l,h};
}
inline I ang(I num,I den){
    assert(den.l>=0);
    if(num.l>=0)return aa(num,den);
    if(num.h<=0)return -aa(-num,den);
    return {dn(-at(-num.l,den.l)-5.e-14),up(at(num.h,den.l)+5.e-14)};
}
inline void show(const char*name,I x){printf("%s [%.9g,%.9g] ",name,x.l,x.h);}


// Angular quadrature with interval endpoints. No optimizing code.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <limits>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
#ifdef __FAST_MATH__
#error Fast math is invalid
#endif
using namespace std;
constexpr double rel=0x1p-49, abs0=0x1p-200;
inline double up(double x){return x+(abs(x)*rel+abs0);}
inline double dn(double x){return x-(abs(x)*rel+abs0);}
struct I{
    double a,b;
    I(double x=0):a(x),b(x){}
    I(double l,double r):a(l),b(r){}
    void verify()const {assert(isfinite(a)&&isfinite(b)&&a<=b);}
    double mid()const{return (a+b)*.5;}
    double mag()const{return max(-a,b);}
};
static_assert(sizeof(I)==2*sizeof(double));
inline I operator+(I x,I y){return {dn(x.a+y.a),up(x.b+y.b)};}
inline I operator-(I x,I y){return {dn(x.a-y.b),up(x.b-y.a)};}
inline I operator-(I x){return {-x.b,-x.a};}
inline I operator*(I x,I y){
    double p=x.a*y.a,q=x.a*y.b,r=x.b*y.a,s=x.b*y.b;
    return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
inline I operator/(I x,I y){
    assert(y.a>0);
    return x*I(dn(1/y.b),up(1/y.a));
}
inline I sq(I x){
    double h=x.mag(),l=max(0.,max(x.a,-x.b));
    return {max(0.,dn(l*l)),up(h*h)};
}
inline I root(I x){
    assert(x.b>=0);
    return {max(0.,dn(sqrt(max(x.a,0.)))),up(sqrt(x.b))};
}
inline I hull(I x,I y){return {min(x.a,y.a),max(x.b,y.b)};}
inline I decimal(int x,int n=1000){return I(x)/n;}
inline I readI(){
    I x;
    assert(fread(&x,sizeof(I),1,stdin)==1);x.verify();return x;
}
inline I readD(istream& in){
    long long m;
    assert(in>>m && abs(m)<1000000000);
    return decimal(int(m),10000000);
}


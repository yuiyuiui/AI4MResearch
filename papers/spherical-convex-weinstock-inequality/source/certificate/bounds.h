#pragma once
// Interval calculations for the radial and angular comparisons. Use strict
// binary64 arithmetic, default rounding, no fast-math or FP contraction.
#ifdef __FAST_MATH__
#error "Compile without fast-math and with contraction disabled."
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <cstdio>
#include <vector>
#include <stdexcept>
#include <cfenv>
using std::min;
using std::max;
using std::vector;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
inline void require(bool b, const char* msg="range error"){ if(!b) throw std::runtime_error(msg); }
inline double lo(double a){return a-(std::abs(a)*0x1p-50+1.e-260);}
inline double hi(double a){return a+(std::abs(a)*0x1p-50+1.e-260);}
struct I {
    double l,h;
    I(double a=0):l(a),h(a){ require(a>=-1e200 && a<=1e200); }
    I(double a,double b):l(a),h(b){ require(l<=h && l>=-1e200 && h<=1e200); }
    double mid() const {return (l+h)*.5;}
};
inline I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
inline I meet(I a,I b){return {max(a.l,b.l),min(a.h,b.h)};}
inline I pos(I a){return {max(a.l,0.),max(a.h,0.)};}
inline I ab(I a){return {max({a.l,-a.h,0.}),max(a.h,-a.l)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator+(I a,I b){return {lo(a.l+b.l),hi(a.h+b.h)};}
inline I operator-(I a,I b){return {lo(a.l-b.h),hi(a.h-b.l)};}
inline I operator*(I a,I b){
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {lo(min(min(p,q),min(r,s))),hi(max(max(p,q),max(r,s)))};
}
inline I operator/(I a,I b){require(b.l>0,"division"); return a*I(lo(1/b.h),hi(1/b.l));}
inline I sq(I a){a=ab(a); return {max(0.,lo(a.l*a.l)),hi(a.h*a.h)};}
inline I rt(I a){require(a.l>=0,"sqrt"); return {max(0.,lo(std::sqrt(a.l))),hi(std::sqrt(a.h))};}
inline I pw(I a,int n){
    require(n>=0,"power"); I v=1;
    for(;n;n>>=1){ if(n&1) v=v*a; a=sq(a); }
    return v;
}
inline I circ(){return {3.141592653589792,3.141592653589794};}
inline I hemi(int m){ I u=(m%2==0)?circ()/2:I(1); for(int k=m;k>1;k-=2) u=u*(k-1)/k;return u; }
inline I atanSmall(I x){
    require(ab(x).h<=.42);
    I t=0;
    for(int i=24;i>=0;--i)t=I(1)/(2*i+1)-sq(x)*t;
    return x*t+I(-1e-19,1e-19);
}
inline I arc(I c,I s){I x=s/(1+c); return 4*atanSmall(x/(1+rt(1+sq(x))));}
inline I vol(int m,I c,I s){
    I u=m%2?1-c:arc(c,s),p=m%2?s:I(1);
    for(int k=m%2+2;k<=m;k+=2){p=p*s;u=((k-1)*u-c*p)/k;p=p*s;}
    return u;
}
struct Geo {
    I x,S,s,A,p,H;
    Geo()=default;
    Geo(int m,I X):x(X),S(1-sq(x)/m),s(rt(S)),A(pw(s,m)),p(A/s),H(x/s){}
    // x=sqrt(m)*cos r, S=sin^2 r, A=sin^m r, p= -dU/dx, H=dA/dU.
};
inline I capZ(int m,I c,I s){
    I x=sq(s);
    if(x.h<.57){
        I h=0,p=1;
        for(int i=0;i<70;++i){h=h+p/(m+2*i+1);p=p*x*(2*i+1)/(2*i+2);}
        h=h+I(0,(p/((m+141)*(1-x))).h);
        return 1/h-m*c;
    }
    return pw(s,m+1)/vol(m,c,s)-m*c;
}
struct Radial {
    int m,N,top;
    I root,M;
    vector<Geo> e;
    vector<I> U,zc,W,K;
    Radial(int m_,int steps,double xmax):m(m_),N(steps),top(int(xmax*N+.5)),root(rt(m)),M(root*hemi(m)),
        e(top+1),U(top+1),zc(top+1),W(top+1),K(top+1){
        require(std::fegetround()==FE_TONEAREST);
        e[0]=Geo(m,0);U[0]=M;
        for(int i=1;i<=top;i++){
            e[i]=Geo(m,I(i)/N);
            // Composite midpoint on the decreasing density, |p''(x)| <= 1+x^2.
            I pm=pw(rt(1-sq(I(2*i-1)/(2*N))/m),m-1);
            double err=((1+sq(e[i].x))/(24*I(N)*N*N)).h;
            U[i]=U[i-1]-pm/N+I(-err,err);
        }
        if(m>=40) for(int i=0;i<=top;i++) W[i]=I(m)/3;
        else {
            int j=int(std::sqrt(m*.995)*N);
            require(j>=top);
            vector<I> z(j+1),s2(j+1);
            for(int i=0;i<=j;i++){
                I c=I(i)/(N*root);
                s2[i]=1-sq(c);
                z[i]=capZ(m,c,rt(s2[i]));
            }
            I c0=I(j)/(N*root);
            require(c0.l>.99 && (3*(m+1)*sq(c0)-2-2/pw(c0,3)).l>0);
            I next=I(((m+1)*pw(c0,3)).l);
            // A nondecreasing piecewise linear subsolution, constant for x < stop/N. Slopes refer to the x variable.
            int stop=N/16;
            for(int i=j-1;i>=stop;i--){
                I zz=hull(z[i],z[i+1]), x=hull(I(i)/N,I(i+1)/N);
                I t=meet(x*zz/root,{0,1}),b=meet((1-t)/hull(s2[i],s2[i+1]),{0,1});
                I E=m+2*t-sq(zz),rhs=E-2*t*b;
                next=min(next.l,E.l);
                double d=pos(((3-2*b)*next-rhs)/x).h;
                next=(next-I(d)/N).l;
                if(i<=top)W[i]=next;
            }
            for(int i=stop-1;i>=0;--i){
                I zz=hull(z[i],z[i+1]),x=hull(I(i)/N,I(i+1)/N);
                I t=meet(x*zz/root,{0,1}),b=meet((1-t)/hull(s2[i],s2[i+1]),{0,1});
                I E=m+2*t-sq(zz);
                next=min({next.l,E.l,((E-2*t*b)/(3-2*b)).l});
            }
            for(int i=0;i<stop;i++)W[i]=next;
            for(int i=0;i<=top;i++)zc[i]=z[i];
        }
        for(int i=0;i<=top;i++){
            if(m>=40){
                if(U[i].l>0) zc[i]=e[i].A*e[i].s*root/U[i]-e[i].x*root;
                else zc[i]=hull(1,root);
                zc[i]=meet(zc[i],hull(1,root));
            }
            double zhi=i?min(zc[i].h,(root/e[i].x).h):zc[0].h;
            // On [i/N,(i+1)/N] use decreasing z and nondecreasing energy weight.
            K[i]=W[i]*e[min(i+1,top)].s/(zhi*root);
            require(K[i].l>0);
        }
    }
};

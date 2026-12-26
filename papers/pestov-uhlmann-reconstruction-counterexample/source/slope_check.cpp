// Certify the two dimensionless Schur bounds in the uniform contraction calculation.
// Compile with clang++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <cfenv>
using std::min;
using std::max;
using std::sqrt;
using Real=double;
using U=uint64_t;
static_assert(std::numeric_limits<Real>::is_iec559 && sizeof(Real)==8);
static inline Real up(Real a) {
    assert(a>=0 && std::isfinite(a));
    return std::bit_cast<Real>(std::bit_cast<U>(a)+1);
}
static inline Real dn(Real a) {
    assert(std::isfinite(a));
    return a<=0 ? 0 : std::bit_cast<Real>(std::bit_cast<U>(a)-1);
}
static inline Real plus(Real a,Real b){return up(a+b);}
static inline Real minus(Real a,Real b){return a<=b ? 0 : up(a-b);}
static inline Real times(Real a,Real b){return a==0||b==0?0:up(a*b);}
static inline Real divu(Real a,Real b){return a==0?0:up(a/b);}
static inline Real rt(Real a){return a==0?0:up(sqrt(a));}
static inline Real lr(Real a){return dn(sqrt(a));}
static inline Real hypotU(Real x,Real y){return rt(plus(times(x,x),times(y,y)));}
static inline Real hypotL(Real x,Real y){return lr(dn(dn(x*x)+dn(y*y)));}
static inline Real cu(Real x){return times(x,times(x,x));}
static inline Real cl(Real x){return dn(x*dn(x*x));}
static const Real piLo=3.14159;
static const Real F0=3.709;
static inline Real logU(Real x){
    // x>=1. Atanh series, m in [1,2).
    if(x<=1)return 0;
    int e;
    Real m=std::frexp(x,&e)*2;
    Real z=divu(minus(m,1),dn(m+1)),z2=times(z,z);
    Real p=0;
    for(int j=19;j>=1;j-=2) p=plus(divu(1,j),times(p,z2));
    return plus(plus(times(2,times(z,p)),1.0e-10),times(.693147181,e-1));
}
static inline Real atanu(Real x){
    Real t=divu(x,dn(1+hypotL(1,x)));
    return times(2,plus(minus(t,dn(cl(t)/3)),divu(times(cu(t),times(t,t)),5)));
}
static inline Real fU(Real x) {return divu(1,hypotL(x,1));}
static inline Real fL(Real x) {return dn(1/hypotU(x,1));}
static inline Real kU(Real x,Real y){
    return divu(y,cl(hypotL(1,x)));
}
static inline Real kL(Real x,Real y){
    return dn(x/cu(hypotU(1,y)));
}
static inline Real TU(Real b,Real p){
    return min(divu(rt(plus(b,p)),p),divu(plus(times(.848,rt(p)),divu(times(b,rt(b)),p)),p));
}
static inline Real FU(Real a,Real p){
    Real res=divu(F0,lr(p));
    if(a>0){
        Real r=divu(a,p);
        res=min(res,divu(plus(2,logU(plus(r,hypotU(1,r)))),lr(a)));
    }
    return res;
}
// F envelope integral over [x,y] where argument has slope +/-1,
// has minimum p and never vanishes in the open interval.
static inline Real FI(Real a,Real p,Real w) {
    return p==0 ? times(2*F0,rt(w)) : times(w,FU(a,p));
}
static inline Real FI0(Real p,Real w) {
    return p==0 ? times(2*F0,rt(w)) : divu(times(w,F0),lr(p));
}
struct Bounds {
    Real R=0,C=0;
};
struct Sum {
    Real r0=0,r1=0,r2=0,c00=0,c01=0,c1=0,c2=0;
    Real a,b,s;
    int n;
    long long cells=0;
    // alpha <= scaled r <= b, with alpha denoted by a.
    // r0,c00,c01 common, r1,c1 for G-C, r2,c2 for G+C.
    void cell(Real x,Real y,int kind){
        if(y<=x)return;
        ++cells;
        Real w=minus(y,x);
        Real u=dn(s+x),v=plus(s,y);
        Real p= x>=s?dn(x-s):dn(s-y);
        Real k=kU(x,y);
        if(kind==0 || kind==4){ // column uses [0,b], row uses [0,a]
            Real Fr=FI0(p,w);
            if(kind==0 && p>0){
                Fr=times(w,min(divu(logU(divu(v,p)),lr(a)),
                    times(F0,minus(divu(1,lr(p)),dn(1/rt(v))))));
            }
            if(kind==0) r0=plus(r0,times(k,Fr));
            // f(|t-s|)-f(t+s)=4ts/(uv(u+v)), u,v the two hypotenuses.
            Real h1=hypotL(1,p),h2=hypotL(1,u);
            Real dc=divu(times(4*s,rt(plus(b,y))),dn(dn(h1*h2)*dn(h1+h2)));
            if(x>0)dc=min(dc,times(TU(b,x),minus(fU(p),fL(v))));
            c00=plus(c00,times(w,dc));
        }else if(kind==1){ // [a,b+s]
            r0=plus(r0,times(k,plus(FI(a,p,w),FI(a,x,w))));
            Real tc=x==0?times(2.829,rt(w)):times(w,min(TU(b,x),divu(1.41422,lr(x))));
            c01=plus(c01,times(tc,plus(fU(p),fU(x))));
        }else if(kind==2||kind==3){ // [a,s] and [a+s,infinity)
            bool near=kind==2;
            Real z=minus(divu(s,cl(hypotL(1,u))),near?kL(x,y):0);
            r1=plus(r1,times(times(2,z),FI(a,x,w)));
            Real t=TU(b,u);
            if(near){
                // On the support of the positive part h/(p+s) >= sqrt(p/s).
                Real e=dn(x/v);
                Real d=dn(dn(2*lr(lr(cl(e))))/up(3*rt(v)));
                t=minus(t,d);
            }
            Real delta=near?minus(s,x):s;
            c1=plus(c1,times(2*w,divu(times(times(delta,fU(x)),t),u)));
            if(!near){
                Real DF=times(F0,minus(divu(1,lr(x)),dn(1/rt(v))));
                if(a>0)DF=min(DF,divu(logU(divu(v,x)),lr(a)));
                r2=plus(r2,times(times(2*w,k),DF));
                c2=plus(c2,times(times(2*w,TU(b,x)),minus(fU(x),fL(v))));
            }
        }
    }
    // Use graded cells at zero and s. Their exact widths enter each estimate.
    void run(Real x,Real y,int kind) {
        if(y<=x)return;
        const Real corner=0x1p-32;
        while(x<y){
            Real dist=min(x,std::abs(x-s));
            Real step=max(corner,dist)/n;
            Real next=min(y,max(up(x),x+step));
            if(x<s) next=min(s,next);
            assert(x<next);
            cell(x,next,kind);
            x=next;
        }
    }
};
static long long countBoxes=0,countCells=0,passed=0;
static Real worstR=0,worstC=0;
Bounds check(Real a,Real b,Real s,Real t,int n) {
    ++countBoxes;
    Real Y=divu(t,s);
    Real alpha=dn(a/Y);
    Sum z;
    z.a=alpha;z.b=b;z.s=s;z.n=n;
    z.run(0,alpha,0);
    z.run(alpha,b,4);
    z.run(alpha,plus(b,s),1);
    z.run(alpha,s,2);
    z.run(dn(alpha+s),0x1p26,3);
    countCells+=z.cells;
    Real Q=rt(hypotU(1,b)),q=lr(hypotL(1,a));
    // High-frequency cross bounds (19),(20); use q_high=sqrt(1+1/r²).
    Real Yb=divu(rt(b),lr(hypotL(1,b)));
    Real roa=divu(times(atanu(b),Yb),piLo);
    // sqrt(q_high) min(1/sqrt(2), r) peaks at 1/sqrt(2).
    Real rob=times(.2672,min(.931, times(rt(b),Q)));
    Real Roff=times(.98,min(.56,plus(roa,rob)));
    Real Coff=times(.98,times(.531,Yb));
    Real tailR=2e-10,tailC=.0007;
    Real R=plus(Roff,divu(times(times(Q,times(Y,rt(Y))),plus(z.r0,plus(max(z.r1,z.r2),tailR))),2*piLo));
    Real C=plus(Coff,divu(times(rt(Y),plus(plus(times(times(Y,Y),z.c00),z.c01),
                       plus(max(z.c1,times(times(Y,Y),z.c2)),times(times(Y,Y),tailC)))),dn(2*piLo*q)));
    return {R,C};
}
static const double targetR=1.035, targetC=.956;
static int deepest=0;
static long long attempts[64]={};
bool recurse(Real a,Real b,Real s,Real t,int depth) {
    int n=depth<4?6:depth<7?16:depth<10?36:depth<13?72:128;
    ++attempts[depth];deepest=max(deepest,depth);
    Bounds h=check(a,b,s,t,n);
    if(h.R<targetR && h.C<targetC){
        worstR=max(worstR,h.R);worstC=max(worstC,h.C);
        ++passed;
        return true;
    }
    if(depth>=23){
        std::printf("FAIL %.12g %.12g %.12g %.12g R=%.12g C=%.12g\n",a,b,s,t,h.R,h.C);
        return false;
    }
    if((b-a)/(1+b)>(t-s)/t*1.8){
        Real m=(a+b)/2;
        return recurse(a,m,s,t,depth+1)&&recurse(m,b,s,t,depth+1);
    }else{
        Real m=(s+t)/2;
        return recurse(a,b,s,m,depth+1)&&recurse(a,b,m,t,depth+1);
    }
}
// The nonvanishing large-s terms, integrated directly. Bounds on the
// discarded terms and other unbounded regions are proved in the uniform contraction calculation.
static void far_s() {
    const Real cut=0x1p26;
    Real mxR=0,mxC=0;
    for(int i=0;i<4096;++i){
        Real a=i/32.,b=(i+1)/32.;
        Real x=a;
        Real M=0,N=0;
        while(x<cut){
            Real y=min(cut,x+max(0x1p-30,x)/100);
            assert(y>x);
            Real w=minus(y,x);
            M=plus(M,times(kU(x,y),FI(a,x,w)));
            Real tc=x==0?times(2.829,rt(w)):times(w,min(TU(b,x),divu(1.41422,lr(x))));
            N=plus(N,times(tc,fU(x)));
            x=y;
        }
        Real Q=rt(hypotU(1,b)),q=lr(hypotL(1,a));
        Real Yb=divu(rt(b),lr(hypotL(1,b)));
        Real roa=divu(times(atanu(b),Yb),piLo);
        Real rob=times(.2672,min(.931,times(rt(b),Q)));
        Real Roff=times(.98,min(.56,plus(roa,rob)));
        Real Coff=times(.98,times(.531,Yb));
        Real R=plus(Roff,divu(times(Q,plus(M,.0055)),2*piLo));
        Real C=plus(Coff,divu(plus(N,.13),dn(2*piLo*q)));
        mxR=max(mxR,R);mxC=max(mxC,C);
    }
    std::printf("large-s R %.12g C %.12g\n",mxR,mxC);
    assert(mxR<targetR && mxC<targetC);
}
int main(int argc,char**argv){
    assert(std::fegetround()==FE_TONEAREST);
    if(argc==6){
        Bounds t=check(std::atof(argv[1]),std::atof(argv[2]),std::atof(argv[3]),std::atof(argv[4]),std::atoi(argv[5]));
        std::printf("R %.9g C %.9g N %lld\n",t.R,t.C,countCells);return 0;
    }
    far_s();
    for(int i=argc>1?std::atoi(argv[1]):-20;i<(argc>2?std::atoi(argv[2]):20);++i){
        for(int j=-4;j<7;++j){
            Real a=j==-4?0:std::ldexp(1.,j),b=std::ldexp(1.,j+1);
            if(!recurse(a,b,std::ldexp(1.,i),std::ldexp(1.,i+1),0))return 1;
        }
        std::printf("through s<=2^%d R<%.9g C<%.9g boxes %lld cells %lld depth %d\n",i+1,up(worstR),up(worstC),countBoxes,countCells,deepest);
        std::fflush(stdout);
    }
    std::printf("passed %lld boxes\n",passed);
}

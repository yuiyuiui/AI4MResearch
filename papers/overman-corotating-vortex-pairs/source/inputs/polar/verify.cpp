// Enclose the vertical quotient and the radial projection over the whole tube.
// Build with clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math verify.cpp -o verify
#include "../tube.h"
#include <cfenv>
#include <limits>
#ifdef NDEBUG
#error This checker requires assertions
#endif
#ifdef __FAST_MATH__
#error Fast math is unsupported
#endif

namespace {
constexpr double center0=13./32, center1=41./64, upper_pi=3.141592653589794;
constexpr double targetV=1.,targetM=1./1024;
using std::isfinite;

I amplitude(I q,I t) {
    I w(INF,-INF);
    for (int i=cell(q.l,qs,nq);i<nq-1&&qs[i]<=q.h;i++)
    for (int j=cell(t.l,ts,nt);j<nt-1&&ts[j]<=t.h;j++) {
        I Q=meet(q,I(qs[i],qs[i+1])),T=meet(t,I(ts[j],ts[j+1]));
        assert(Q.l<=Q.h&&T.l<=T.h);
        I low=tab(Q,T,-1,i,j).w,high=tab(Q,T,1,i,j).w;
        w=hull(w,I(low.l,high.h));
    }
    assert(w.l>0&&w.l<=w.h);
    return w;
}
I height(I q,I t) {return pos(root(G(q,t))*amplitude(q,t));}
void center() {
    assert(qs[0]==0&&ts[0]==0&&qs[nq-1]==1&&ts[nt-1]==1);
    for(int i=0;i<nq;i++)for(int j=0;j<nt;j++) {
        assert(i==0||qs[i-1]<qs[i]);
        assert(j==0||ts[j-1]<ts[j]);
        assert(coeff(i,j,-1)>0&&coeff(i,j,-1)<coeff(i,j,1));
    }
    double m0=1,m1=0;
    for(int i=0;i<128;i++)for(int j=0;j<512;j++) {
        I q(i/128.,(i+1)/128.),t(j/512.,(j+1)/512.);
        I v=sq(height(q,t));
        // Each subtracted function is harmonic outside the right patch and vanishes at infinity.
        double x=v.l;
        for(int k=1;k<=16;k++) {
            double y=k==16?v.h:v.l+(v.h-v.l)*k/16;
            assert(x<=y&&y<=v.h);
            auto h=[&](I a){I r=a;return r/(sq(r)+I(x,y));};
            auto test=[&](I s,bool rev){
                if(q.h<=.5)return s-.213*h(s-.5)-.0286*h(s-.8);
                if(rev)return s-.1152*h(s-.4)-.0278*h(s-.55)-.0354*h(s-.75)-.0092*h(s-.9);
                return s-.1192*h(s-.4)-.0281*h(s-.55)-.0522*h(s-.75)-.01*h(s-.9);
            };
            m0=min(m0,test(t,false).l);
            m1=max(m1,(1-test(1-t,true)).h);
            x=y;
        }
    }
    printf("center bounds %.12g %.12g\n",m0,m1);
    assert(m0>center0&&m1<center1);
    I w=amplitude(I(.999,1),I(0,.125));
    show("small x width",w);puts("");
    assert(w.l>.64&&w.h<1.25);
}
// L(d,F), dropping -2F. Only d>=0.
I L(I d,I f) {
    if(f.h==0)return 0;
    I r=sq(d)+sq(f);
    assert(r.l>0);
    return f*logb(r)+2*d*aa(f,d);
}
// Endpoint difference U(q,s,F), for point q,s and a point or small interval F.
I U(double q,double s,I f) {
    if(f.h==0)return 0;
    I v=L(pos(I(1)-s),f)-L(s,f);
    if(q==0)return v;
    I A=pos((I(1)-q)/I(q)+s);
    if(q<.01)return v+2*aa(f,A+I(0,1));
    return v+L(A+1,f)-L(A,f);
}
// U decreases in s and increases in q. Its F derivative has sign
// 1+a-2s(s+a)+2F^2. Take endpoints and a possible minimum.
I extrema(I q,I s,I f) {
    double h=max(U(q.h,s.l,f.l).h,U(q.h,s.l,f.h).h);
    double l=min(U(q.l,s.h,f.l).l,U(q.l,s.h,f.h).l);
    if(q.l>0) {
        I a=pos((I(1)-q.l)/I(q.l));
        I z=s.h*(I(s.h)+a)-.5*(1+a);
        if(z.h>=0) {
            I w=meet(f,root(z));
            if(w.l<=w.h) {
                if(w.l<=0) {
                    // A root at F=0 can occur only with s strictly between 0 and 1.
                    assert(s.h>0&&s.h<1);
                }
                l=min(l,U(q.l,s.h,w).l);
            }
        }
    }
    assert(l<=h&&isfinite(l)&&isfinite(h));
    return I(l,h);
}
// Horizontal strip derivative, with d = signed horizontal difference.
I strip(I d,I y,I f) {
    if(d.l<=0&&d.h>=0)return sym(upper_pi);
    I w=ab(d);
    I v=aa(pos(2*w*f),sq(w)+sq(y)-sq(f));
    v=meet(v,ang(f-y,w)+ang(f+y,w));
    assert(v.l<=v.h);
    return d.l>0?v:-v;
}
// Lower bound on V_y / y for one strip, also valid at y=0.
// Derivative in f has sign d^2+y^2-f^2, so take f endpoints.
// The reflected strip uses scaled distance d=q*(x+u) and scale=q.
double lowerY(I d,I y,double f,I scale) {
    if(f<=0||scale.l<=0)return 0;
    I z=sq(scale);
    double a=sq(d).h,b=(sq(I(f)-y)*z).h;
    double den=up(a+b);
    assert(den>0);
    I v=4*f*z/I(den);
    // log(1+v*y)/(2*y) decreases in y and increases in v.
    double low=y.h==0?.5*v.l:(.5*logb(1+v*y.h)/I(y.h)).l;
    // atanh(w)>=w with w=2*f*y/(D^2+f^2+y^2)
    double low2=(2*f*z/(I(a)+z*(sq(f)+sq(y)))).l;
    return max(0.,max(low,low2));
}
double boundY(I d,I y,I f,I scale) {
    return min(lowerY(d,y,f.l,scale),lowerY(d,y,f.h,scale));
}

struct StripBox{I s,f,U;};
struct Partition {
    I q;
    vector<StripBox> v;
    int nf;
    Partition(I q,int n,int nf,int tail=0):q(q),nf(nf){
        auto append=[&](double a,double b) {
            assert(a<b);
            I s(a,b);
            I F=height(q,s);
            double lo=F.l;
            for(int i=1;i<=nf;i++) {
                double hi=i==nf?F.h:F.l+(F.h-F.l)*i/nf;
                assert(hi>=lo&&hi<=F.h);
                I f(lo,hi);
                v.push_back({s,f,extrema(q,s,f)});
                lo=hi;
            }
        };
        double edge=0.;
        if(tail) {
            edge=std::ldexp(1./n,-tail);
            append(0,edge);
            for(int k=0;k<tail;k++){
                double step=edge*.25;
                for(int i=0;i<4;i++){append(edge,edge+step);edge+=step;}
            }
            assert(edge==1./n);
        }
        for(int i=tail?1:0;i<n;i++)append(double(i)/n,double(i+1)/n);
    }
};
struct Result{double V,M0,M1;};
Result enclose(const Partition &P,I t,I y) {
    I q=P.q,N=pos((1-q)+2*q*t),g=sq(y);
    I d[2]={t-center0,t-center1};
    I V=0,M[2]={0,0};
    for(size_t k=0;k<P.v.size();) {
        I s=P.v[k].s,ds=I(s.h)-s.l,D=t-s,E=pos((1-q)+q*(t+s));
        double mv=INF, mm[2]={INF,INF};
        for(int j=0;j<P.nf;j++){
            auto p=P.v[k++];
            I f=p.f,U=p.U;
            I X=strip(D,y,f)+strip(E,pos(q*y),pos(q*f));
            if(D.h<0) {
                auto pair=[&](I z) {
                    I den=E*(-D)+q*sq(z);
                    assert(den.l>0);
                    return -ang(z*N,den);
                };
                X=meet(X,pair(f-y)+pair(f+y));
            }
            assert(X.l<=X.h&&isfinite(X.l)&&isfinite(X.h));
            I B=I(boundY(D,y,f,1))+boundY(E,y,f,q);
            I projectedX=X-N*U,projectedY=B-2*q*U;
            mv=min(mv,projectedY.l);
            for(int h=0;h<2;h++)
                mm[h]=min(mm[h],(d[h]*projectedX+g*projectedY).l);
        }
        V=V+ds*mv;
        for(int h=0;h<2;h++)M[h]=M[h]+ds*mm[h];
    }
    assert(isfinite(V.l)&&isfinite(M[0].l)&&isfinite(M[1].l)&&N.h>0.);
    return {V.l,dn(M[0].l/N.h),dn(M[1].l/N.h)};
}
struct Rect{I q,t;};
void cover() {
    vector<Rect> need;
    for(int i=0;i<16;i++)for(int j=0;j<32;j++)need.push_back({I(i/16.,(i+1)/16.),I(j/32.,(j+1)/32.)});
    double leastV=INF,leastM=INF;
    size_t passed=0,analytic=0;
    for(int level=0;!need.empty()&&level<=24;level++) {
        int n=64<<min(level,2),ny=4<<min(level,2),nf=2<<min(level,2);
        vector<Rect> next;
        std::sort(need.begin(),need.end(),[](Rect x,Rect y){return x.q.l<y.q.l;});
        size_t near=0;
        size_t pass=0,tested=0;
        for(size_t i=0;i<need.size();) {
            I q=need[i].q;
            int tail=q.l>=.875?max(0,level+1):0;
            Partition P(q,n,nf,tail);
            do {
                assert(need[i].q.l==q.l&&need[i].q.h==q.h);
                I t=need[i++].t;
                if(q.l>.999 && (.5*((1-q)/q)+t).h<=0x1p-22){
                    analytic++;near++;
                    continue;
                }
                I y=height(q,t);
                double lo=y.l;
                bool ok=true;
                double lv=INF,lm=INF;
                for(int j=1;j<=ny;j++){
                    double hi=j==ny?y.h:y.l+(y.h-y.l)*j/ny;
                    assert(lo<=hi&&hi<=y.h);
                    auto z=enclose(P,t,I(lo,hi));
                    double m=min(z.M0,z.M1);
                    tested++;
                    assert(isfinite(m)&&isfinite(z.V));
                    if(z.V<=targetV||m<=targetM){ok=false;break;}
                    lv=min(lv,z.V);lm=min(lm,m);
                    lo=hi;
                }
                if(ok){passed++;pass++;leastV=min(leastV,lv);leastM=min(leastM,lm);}
                else {
                    assert(t.l<t.mid()&&t.mid()<t.h&&q.l<q.mid()&&q.mid()<q.h);
                    for(I T:{I(t.l,t.mid()),I(t.mid(),t.h)})
                    for(I Q:{I(q.l,q.mid()),I(q.mid(),q.h)})next.push_back({Q,T});
                }
            } while(i<need.size()&&need[i].q.l==q.l);
        }
        assert(need.size()==pass+near+next.size()/4);
        printf("depth %d  boxes %zu  y-tests %zu  accepted %zu  small-x %zu  children %zu\n",
               level,need.size(),tested,pass,near,next.size());
        fflush(stdout);
        need.swap(next);
    }
    assert(need.empty()&&leastV>targetV&&leastM>targetM);
    printf("accepted %zu  small-x %zu  unresolved %zu\n",passed,analytic,need.size());
    printf("accepted-box lower bounds %.16a %.16a\n",leastV,leastM);
}
}
int main() {
    static_assert(std::numeric_limits<double>::is_iec559&&sizeof(double)==8);
    assert(std::fegetround()==FE_TONEAREST);
    assert(dn(0)<0&&up(0)>0&&dn(1.)<1&&up(-1.)>-1);
    center();
    cover();
}

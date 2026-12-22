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
inline I density(I x){
    assert(x.a>0);
    double a=pow(x.b,-.4),b=pow(x.a,-.4);
    I l=dn(a-abs(a)*0x1p-42), r=up(b+abs(b)*0x1p-42);
    assert(l.a>0 && l.a<=r.a);
    assert((sq(sq(l)*x.b)*l).b<1 && (sq(sq(r)*x.a)*r).a>1);
    return {l.a,r.a};
}
struct Means{I t,l;};
inline Means means(I a,I b,int k,bool positive){
    if(!k){
        if(positive)return {(2*a+b)/3,(a+b)/2};
        return {3*a*b/(a+2*b),root(a*b)};
    }
    I m=root(a*b);
    auto c=means(a,m,k-1,positive),d=means(m,b,k-1,positive);
    return {(c.t+d.t+2*c.l)*.25,(c.l+d.l)*.5};
}
const I rt=root(2), scale=2*decimal(847)*decimal(1469,100), unit=rt*scale/25;
constexpr int M=23,NK=36,NS=3+NK+1;
const double knots[M]={0.,.125,.25,.375,.5,.75,1.,1.25,1.5,2.,2.5,3.,3.5,4.,5.,6.,7.,8.,9.,10.,11.,12.,14.};
struct Row{
    I x[4],p[2],price,w[M],f[M],v[3];
    I H=I(0,6e-8),J=I(0,4e-13),c=0;
    I base=I(0,1e-6);
    I raw[NS]={},pos[NS]={};
    I sigma[4];
    Row(istream &in){
        for(I& a:x){a=readD(in);assert(a.a>0);}
        p[0]=readD(in);p[1]=readD(in);
        price=readD(in);assert(price.a>0&&price.b<.06);
        for(I& a:w){a=readD(in);assert(a.a>0);}
        for(int k=0;k<M-1;k++)f[k]=readD(in);
        f[M-1]=0;
        for(I& a:v){a=readD(in);assert(a.mag()<2);}
        const double norms[]={36.1941,4.2059,11.767,3.};
        for(int k=0;k<4;k++)sigma[k]=x[k]/norms[k];
    }
    I pick(const I* ar,double t){
        int i=0;
        while(i<M-1&&knots[i+1]<=t)i++;
        if(i==M-1)return ar[i];
        return ar[i]+(ar[i+1]-ar[i])*((I(t)-knots[i])/(knots[i+1]-knots[i]));
    }
};
struct Angle{
    I weight,s,c,A[18],B[18];
    void read(){
        weight=readI();s=readI();c=readI();
        for(I& a:A)a=readI();
        for(I& a:B)a=readI();
    }
};
struct Sample{
    I weight,omega,phi,re[2],im[2],L[2],Q,velocity[3][2];
};
struct Radial{
    I t0,t1,r,z,m,sh,nu,lo,hi,price,p2,p3,Z,u,psi[3][2],G,ta,tb,ea,eb,fa[18],fb[18],fc[18];
    void read(){
        t0=readI();t1=readI();r=readI();z=readI();m=readI();sh=readI();nu=readI();
        lo=readI();hi=readI();price=readI();p2=readI();p3=readI();Z=readI();u=readI();
        for(auto &a:psi){a[0]=readI();a[1]=readI();}
        G=readI();ta=readI();tb=readI();ea=readI();eb=readI();
        for(I& a:fa)a=readI();
        for(I& a:fb)a=readI();
        for(I& a:fc)a=readI();
        assert(t0.a>0 && t1.a>t0.b && m.a>0 && p2.a>0 && p3.a>0 && Z.a>0 && nu.a>0);
    }
    void table(const vector<Angle>& ar,vector<Sample>& vec,I q,I &top){
        I center=0,rad=sq(tb)-q*sq(ta),a=1-z,b=1+z;
        I wt=(1+decimal(7,100)*25/(104*sq(r*hull(t0,t1))))/decimal(107,100);
        top=-1000;
        for(size_t i=0;i<ar.size();i++){
            const auto &x=ar[i];auto &s=vec[i];
            I d=sq(a)+4*z*sq(x.s),den=root(d);
            I W=density(d);
            I ah=0,bh=0,ch=0;
            for(int j=0;j<18;j++){
                ah=ah+fa[j]*x.A[j];bh=bh+fb[j]*x.A[j];ch=ch+fc[j]*x.B[j];
            }
            I ua=ta+ah,ub=tb+bh;
            I az=bh*(2*tb+bh)+sq(ch)-q*ah*(2*ta+ah);
            s.phi=(W-1)*rad+W*az;
            center=center+x.weight*s.phi;
            I Zlow=(rad+az-2*eb*root(sq(ub)+sq(ch))-q*ea*(2*ua.mag()+ea)).a;
            auto meansUp=means(W.b,hi,3,true);
            I T=Zlow.a>=0 ? means(W.a,lo,3,false).t : meansUp.t;
            I vol=(I((G*ub-ua).mag())+G*eb+ea)*meansUp.l;
            s.Q=I(((-Zlow*T+16*sq(vol)/(26*wt))/unit).b);
            s.Q.verify();
            top=max(s.Q.b,top.b);
            s.weight=x.weight;s.omega=a*b/d;
            s.re[0]=b*x.s/den;s.im[0]=-a*x.c/den;
            s.re[1]=-s.im[0];s.im[1]=s.re[0];
            for(int k=0;k<2;k++){
                s.L[k]=(-1+z*x.A[0])*s.re[k]-z*x.B[0]*s.im[k];
                for(int j=0;j<3;j++)s.velocity[j][k]=rt*(s.re[k]*psi[j][0]*x.A[j]-s.im[k]*psi[j][1]*x.B[j]);
            }
        }
        for(auto &s:vec)s.phi=m*(s.phi-center)*125/scale;
        center.verify();
    }
};
struct Sums{
    I d[2]={},f[2]={},k[2]={};
    void add(const Sample& a,const Row &r,I g,I v,I b,I w,I top){
        I ang=a.weight*a.omega/(w+2*(top-a.Q));
        for(int j=0;j<2;j++){
            I X=a.re[j]*a.phi;
            for(int l=0;l<3;l++) X=X+r.v[l]*a.velocity[l][j];
            I A=2*X/a.omega+(j?-rt:rt)*(g*a.re[j]+v*a.L[j]),B=rt*b*a.re[j];
            d[j]=d[j]+ang*sq(A);f[j]=f[j]+ang*sq(B);k[j]=k[j]+ang*A*B;
        }
    }
    void charge(Row& row,const vector<Sample>& vec,const Radial& a,I top,I* src){
        I dt=a.t1-a.t0;
        double t=(a.t1.mid()+a.t0.mid())*.5;
        I w=row.pick(row.w,t).mid(),dc=row.pick(row.f,t).mid()*t*t;
        I dh=(sq(a.m)*(w+2*(top+row.price*a.price/unit))).b;
        I H=hull(row.H,row.H+dh*dt),c=hull(row.c,row.c+dc*dt);
        I J=row.J+I(0,dt.b)*H;
        I g=c/(a.m*a.sh),v=2*H/(a.m*a.sh),b=dc/a.m;
        for(const auto& z:vec)add(z,row,g,v,b,w,top);
        I D=max(d[0].b,d[1].b),F=max(f[0].b,f[1].b),K=max(k[0].mag(),k[1].mag());
        D.verify();F.verify();K.verify();
        I test=min((row.p[0]*(a.sh/root(1+sq(a.sh)))).b,row.p[1].b);
        I s=root((row.sigma[0]*src[0]+row.sigma[1]*src[1]+row.sigma[2]*src[2]+row.sigma[3]*src[NS-1])/test).mid();
        assert(s.a>0);
        I B=(D+K*s)*a.nu*.5;
        I R=8*J-4*c+(F+K/s)*.5;
        row.base=row.base+B*dt*unit;
        I rem=R.b;
        for(int j=0;j<NS;j++){
            I value=rem*dt*unit*src[j];
            row.raw[j]=row.raw[j]+value;
            row.pos[j]=row.pos[j]+max(0.,value.b);
        }
        row.J=row.J+dt*(row.H+.5*dh*dt);
        row.H=row.H+dh*dt;
        row.c=row.c+dc*dt;
    }
};
int main(int argc,char** argv){
    assert(argc==2 && numeric_limits<double>::is_iec559 && fegetround()==FE_TONEAREST);
    ifstream controls(argv[1]);
    int count; assert(controls>>count && count>=1 && count<=15);
    vector<Row> rows;
    for(int j=0;j<count;j++)rows.emplace_back(controls);
    int n,m,k;
    assert(fread(&n,4,1,stdin)==1 && fread(&m,4,1,stdin)==1 && fread(&k,4,1,stdin)==1);
    assert(n>0&&m>0&&k>0);
    fprintf(stderr,"grid %d %d %d controls %d\n",n,m,k,count);
    I q=readI();assert(q.b<.396);
    vector<Angle> angles(m);
    vector<Sample> samples(m);
    for(auto &a:angles)a.read();
    I z[NS],den[NS]={},rho=1;
    // Geometric grid with rational upper ratio, short final interval.
    for(int j=3;j<NS;j++){
        z[j]=(j==3?decimal(77):(j==NS-1?I(1):z[j-1]*decimal(1075)));
        if(j>3){
            assert(z[j].a>z[j-1].b);
            rho=max(rho.b,(1+sq(z[j]-z[j-1])/(4*z[j]*z[j-1])).b);
        }
    }
    I old=1./65536,H(0,3e-15),J(0,2e-20);
    for(int i=0;i<n;i++){
        Radial a;a.read();
        assert(a.t0.a<=old.b&&a.t0.b>=old.a);
        old=a.t1;
        I src[NS],top;
        src[0]=a.p2;src[1]=a.p3;src[2]=a.Z;
        for(int j=3;j<NS;j++)src[j]=a.Z*a.u/(a.u+z[j]);
        a.table(angles,samples,q,top);
        for(auto& r:rows)Sums().charge(r,samples,a,top,src);
        I dt=a.t1-a.t0;
        I J1=J+dt*(H+.5*sq(a.m)*dt);
        for(int j=0;j<NS;j++)den[j]=den[j]+16*dt*hull(J,J1)*src[j];
        H=H+dt*sq(a.m);
        J=J1;
    }
    assert(old.a<=28&&old.b>=28&&getchar()==EOF);
    fprintf(stderr,"rho %.8f den %.8f %.8f %.8f %.8f\n",rho.b,den[0].mid(),den[1].mid(),den[2].mid(),den[NS-1].mid());
    for(auto& r:rows){
        assert(r.H.a>0&&r.H.mag()<950&&r.J.mag()<1000&&r.J.a>700&&r.c.mag()<200);
        fprintf(stderr,"H %.6f primitive %.6f c %.6f\n",r.H.mid(),r.J.mid(),r.c.mid());
        I f[4]={0,0,0,-1000};
        for(int j=0;j<NS;j++){
            I init=I(0,.000201);
            I A=r.raw[j]+init,B=r.pos[j]+init,Q=den[j]+I(0,.0001);
            A.verify();B.verify();Q.verify();
            I U=A/Q;
            if(j<3)f[j]=U.b;
            else{
                U=(A+(rho-1)*B)/Q;
                if(U.b<0)U=U/rho;
                f[3]=max(f[3].b,U.b);
            }
        }
        r.base.verify();
        printf("%7lld",llround(r.price.mid()*10000000));
        printf(" %8lld",(long long)ceil((r.base*1000000).b));
        for(I a:f)printf(" %8lld",(long long)ceil((a*1000000).b));
        printf("\n");
    }
}


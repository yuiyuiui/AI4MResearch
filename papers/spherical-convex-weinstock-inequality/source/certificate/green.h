#pragma once
#include "kernels.h"
namespace green {
// Minimize over area-factor excess [0,r] and over the gradient length.
inline double slope(int m,double a,double s,double eta,double G,double f,double c,double r){
    if(f<=0 || r<0)return 0;
    I u=max(1.e-12,r),q=I(eta)/a,z=q*sq(G),root=I(m)*s;
    I cap=f-c*u;
    if(cap.l<=0)return 0;
    I end=2*rt(q*cap/(2+u))/root;
    if((z-u*cap).h<=0)end=(cap*u+z)/(root*G*rt(u*(u+2)));
    auto J=[&](I w){return w*(f-z-c*w*(3+w))-z;};
    if(z.l>=f)return end.l;
    double mid=u.h;
    if(c>0)mid=min(mid,std::sqrt(1+max(0.,(f-z.mid())/(3*c)))-1);
    I d=f-z-3*I(c)*mid*(2+I(mid));
    I j=J(mid);
    if((j+d*I(-mid,(u-mid).h)).h<=0)return end.l;
    double l=0,h=u.h;
    if(j.l>0){
        h=mid;
        for(int k=0;k<13;k++){
            double x=(l+h)*.5;
            if(J(x).l>0)h=x;else l=x;
        }
    }
    I low=f-I(c)*h;
    if(low.l<=0)return 0;
    // The unrestricted slope, using F(h) on the first stationary branch.
    I zeta=z/low;
    I v=zeta.l>=1?I(1):rt(pos(1-sq(pos(1-zeta))));
    return min(end.l,(low*v/(G*root)).l);
}
struct Params{
    double B,alpha,eta,weight,qo,proj,frac=1;
};
struct Choice{
    I x,v,J,M,P,lam,e,eta,q,mu,h,l,gamma,err;
    double d,G,init,tar;
    int m,n;
    Choice(const Setup& t,Kernel& K,int a,int b,double cap,double pmin,Params z):m(t.m),n(t.m+1){
        require(z.B>=0 && z.B<1 && z.proj>=0 && z.proj<1 && z.weight>0 && z.qo>=0 && z.frac>0 && z.frac<=1 && z.eta>0);
        x=hull(t.e[a].x,t.e[b].x);
        v=hull(t.U[b],t.U[a]);M=t.M;
        require(v.l>0);
        J=z.B>0?I((v*z.B).mid()):I(0);
        require(J.h<v.l);
        P=pmin;
        I S=1-sq(x)/m,s=rt(S);
        lam=S-cap*I(z.frac);
        e=z.eta;eta=e*m;
        q=z.qo/rt(P);
        mu=n*(1-I(z.proj));h=z.weight*mu/rt(e);
        l=mu*(1-P*sq(q))/(4*h)+h*e*(sq(z.proj)*n/m-.5)/mu;
        gamma=P*q*mu/(2*h);
        err=pos(J*(1-v/M));
        d=K.cap(v,J,gamma);
        G=d>0?K.norm(d,J,z.proj):1.e3;
        init=tar=0;
        if(!d)return;
        I A=sqarea(S,m);
        I r=pos(s/d-1);
        I f=I(cap)*z.frac,c=sq(q)*A*S/n;
        tar=max(0.,((f-c*r)*z.alpha/S).mid());
        init=slope(m,A.h,s.h,eta.l,G,f.l,c.h,r.h);
    }
};
struct Acc {
    I u=0,w=0,z=0,rem=0,cint=0,er=0;
    double D=0;
};
struct Report {
    double worst=100,at=0,x=0;
    int code=0;
    int mode=0;
};
inline bool test(const Choice& o,int N,Report& out,double scale=.995){
    int m=o.m,n=o.n;
    double p0=o.init*scale;
    if(!o.d || p0<=0){out.code=1;return false;}
    I xmax=rt(pos(m*(1-sq(o.d))));
    for(int dir : {1,-1}){
        require(o.x.h<=xmax.h+1);
        bool complete=false;
        Acc v;
        for(int j=0;j<=int((xmax.h+1)*N);j++){
            I X=o.x-I(dir)*I(j)/N;
            if(dir==1 ? X.h<=0 : X.l>=xmax.h){complete=true;break;}
            I x=meet(hull(X,X-I(dir)/N),{0,xmax.h});
            I S=1-sq(x)/m,s=rt(S),A=pw(s,m),H=x/s,base=S-o.lam;
            I du=A/s/N, r=pos(s/o.d-1),xi=x*n/m,cap=o.v-o.J;
            I frac=1;
            if(dir<0 && (v.u+du).h>cap.l){
                double lower=(cap/(v.u+du)).l;
                double upper=v.u.l>0?min(1.,(cap/v.u).h):1.;
                frac=I(min(1.,lower),upper);
            }
            I cz=sq(o.q)*A*S/n;
            I H0=dir*(o.l*frac*v.u+o.h*v.w-o.q*v.z);
            double p=0,DD=v.D,trial=(dir<0?1.e6:0.);
            // First get a pilot upper choice for the slope. Then check with the whole step.
            for(int it=0;it<4;it++){
                I H1=dir*(o.l*frac+o.h*trial-o.q*xi);
                I HH=it?hull(H0,H0+H1*du):H0;
                I f=base+2*o.q*HH*s/n;
                if(dir<0)DD=max(v.D,(o.tar*S+cz*r-f).h);
                I f0=f+DD;
                p=slope(m,A.h,s.h,o.eta.l,o.G,f0.l,cz.h,r.h);
                if(it>0){
                    if(dir>0)break;
                    if(p>=trial || it==3){p=min(p,trial);break;}
                }
                trial=dir<0?p:0;
            }
            if(j==0 && dir<0 && p<p0 && o.J.l>0){out.code=2;out.x=x.mid();return false;}
            if(dir>0&&o.J.l>0)p=min(p,p0+.38*v.u.l);
            if(p<=0){out.code=3;out.x=x.mid();return false;}
            I C=-(2*(S-sq(x)/m)/m+base/S-2*sq(x)/m)/A;
            I H1=dir*(o.l*frac+o.h*p-o.q*xi);
            I cost=o.e*sq(frac)/(2*n);
            I e1=dir*(I(p)-p0);
            I score0=v.rem+frac*v.u*v.w-cost*sq(v.u)-sq(H0)/n;
            I score1=v.cint-DD*H+frac*(v.u*p+v.w)-2*cost*v.u-2*H0*H1/n;
            I score2=C/2+frac*p-cost-sq(H1)/n;
            for(int mode:{0,1}){
                if(mode && !o.J.l)continue;
                I Q0=score0-mode*o.err*v.er;
                I Q1=score1-mode*o.err*e1;
                // Bernstein coefficients of the quadratic on [0,du].
                double val;
                if(j==0){
                    val=score2.l; // linear coefficient is nonnegative by construction and D=0
                    if(DD!=0){out.code=4;return false;}
                }else{
                    val=min({(Q0/sq(v.u)).l,((Q0+Q1*du/2)/(v.u*(v.u+du))).l,
                        ((Q0+Q1*du+score2*sq(du))/sq(v.u+du)).l});
                }
                if(val<out.worst){out.worst=val;out.at=x.mid();out.mode=mode;}
                if(val<=0){out.code=5;out.x=x.mid();return false;}
            }
            v.rem=v.rem+du*(v.cint-DD*H+C*du/2);
            v.cint=v.cint+du*C;
            v.z=v.z+du*xi;v.w=v.w+du*p;v.u=v.u+du;
            v.er=v.er+du*e1;
            v.D=DD;
        }
        require(complete,"angular range");
    }
    return out.worst>0;
}
}

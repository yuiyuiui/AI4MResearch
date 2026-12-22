#pragma once
#include "areas.h"
namespace warp {
struct Node {
    double x,y;
    I s2,t2,p,q,h;
    Node(double X,double Y,int m):x(X),y(Y){
        s2=1-sq(x)/m;t2=1-sq(y)/m;
        p=sqarea(s2,m-1);q=sqarea(t2,m-1);
        h=y/rt(t2);
    }
};
struct Data{
    I C,D,E,U;
    void add(Data b){
        C=hull(C,b.C);D=hull(D,b.D);E=hull(E,b.E);U=U+b.U;
    }
};
struct Bounds{
    double a=-1e100,b=1e100,c=-1e100,d=1e100;
    I plus,minus;
    bool update(I sl,double k,int side){
        if(k<=0)return false;
        I u=rt(I(k)/plus),v=rt(I(k)/minus);
        if(side<=0){
            a=max(a,(sl.h-u).h);
            d=min(d,(sl.l+v).l);
        }
        if(side>=0){
            b=min(b,(sl.l+u).l);
            c=max(c,(sl.h-v).h);
        }
        return a<=b && c<=d;
    }
};
struct Step {
    int m;
    I lam,beta;
    // Construct and check a segment, y linear in x.
    Data make(Node& z,double x1){
        I D=ab(I(x1)-z.x);
        I X=hull(z.x,x1),s=1-sq(X)/m,ph=pos(s-lam);
        I r0=z.s2/z.t2;
        I u0=(z.s2-lam)*pw(rt(r0),m)/beta;
        double rate=min(15.,max(0.,(min(u0.l,rt(pos(u0)).l)/r0.h)));
        if(z.y>4.3 || z.y>std::sqrt(m)-.12) rate=0;
        for(int count=0;;count++){
            require(count<12,"count");
            double y1=z.y+(x1-z.x)*rate;
            I Y=hull(z.y,y1),t=1-sq(Y)/m;
            if(t.l<=0){rate=0;continue;}
            require(x1!=z.x && (x1>z.x ? y1>=z.y : y1<=z.y));
            I d=pos(x1>z.x?(I(y1)-z.y)/D:(I(z.y)-y1)/D);
            I r=s/t;
            // The lower bound uses quadratic interpolation with the endpoint ratios.
            I u=min(r0.l,((1-sq(x1)/m)/(1-sq(y1)/m)).l);
            u=u-pos(u*sq(d)-1)*sq(D)/(4*m*t);
            if(u.l>r.l)r.l=u.l;
            I a=ph/beta*pw(rt(r),m-2);
            I b=rt(pos(ph/beta*pw(rt(r),m-4)));
            double bound=max(0.,min(a.l,b.l));
            if(rate==0||d.h<=bound){
                Node w(x1,y1,m);
                I pp=hull(z.p,w.p);
                I C=(2*(s-sq(X)/m)/m+ph/s-2*sq(X)/m)/rt(s);
                if(ph.l<=0)C=hull(C,2*(s-sq(X)/m)/m/rt(s));
                C=-C/pp;
                I dd=rate==0?I(0):d/(t*rt(t)*pp);
                I E=rate==0?I(0):beta*d/pw(rt(r),m-1);
                z=w;
                return {C,dd,E,D*pp};
            }
            rate=count>=9?0:bound*(1.-1.e-9);
        }
    }
};
struct Acc {
    I u=0,g=0,c=0,d=0,t=0;
    int count=0;
    void add(Data z){
        t=t+z.U*(c+d*z.E+z.U*(z.C+z.D*z.E)/2);
        c=c+z.C*z.U;
        d=d+z.D*z.U;
        u=u+z.U;
        g=g+z.E*z.U;
        count++;
    }
    bool test(Bounds& res,Data p,Data q,int dir){
        I A=p.C*u+p.D*g,B=c+q.E*d,F=p.C+p.D*q.E;
        I R=(p.C+p.D*p.E)/2,S=(q.C+q.D*q.E)/2;
        double minval=1.e99;
        I slope;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            if(!count && i+j<2)continue;
            I den=sq(u)+u*(p.U*i+q.U*j)+p.U*q.U*(i*j)/2;
            I num=t+(p.U*A*i+q.U*B*j)/2+p.U*q.U*F*(i*j)/4;
            if(i==2){den=den+sq(p.U);num=num+R*sq(p.U);}
            if(j==2){den=den+sq(q.U);num=num+S*sq(q.U);}
            minval=min(minval,(num/den).l);
        }
        if(!count)slope=hull(p.E,q.E);
        else{
            slope=g/u;
            for(int i=0;i<2;i++)for(int j=0;j<2;j++){
                if(i+j)slope=hull(slope,(g+p.U*p.E*i+q.U*q.E*j)/(u+p.U*i+q.U*j));
            }
        }
        return res.update(slope,minval,dir);
    }
};
inline bool test(const Setup& r,int a,int b,double cap,double frac,double shift,double wt,int stride){
    int N=r.N,m=r.m;
    require(N>0 && !(N&(N-1)));
    double x0=double(a)/N;
    double la=max(.01,(r.e[a].S-I(cap)*frac).h);
    if(!(frac>0 && frac<=1 && wt>0 && x0+shift>0 && stride>0 && x0>0 && b>a))return false;
    if(x0+shift>=r.root.l-.1 || la>r.e[b].S.l || !(cap>0.))return false;
    Node l(x0,x0+shift,m),h=l;
    I be=I(wt)*(l.s2-la)*sqarea(l.s2,m)/sqarea(l.t2,m);
    Step s{m,I(la),I(be.mid())};
    require(s.beta.l>0);
    Data p=s.make(h,double(a+1)/N);
    for(int j=a+2;j<=b;j++)p.add(s.make(h,double(j)/N));
    I vh=r.root*vol(m,h.y/r.root,rt(h.t2)),ah=sqarea(h.t2,m);
    if(vh.l<=0)return false;
    Bounds res;
    res.plus=1/(2*ah*h.t2*s.beta);
    res.minus=(ah-h.h*vh)/(sq(vh)*s.beta);
    if(res.minus.l<=0)return false;
    if(!res.update(p.E,((p.C+p.D*p.E)/2).l,0))return false;
    for(int dir : {-1,1}){
        Node z=dir<0?l:h;
        Acc acc;
        while(true){
            double x=max(0.,z.x+dir*double(stride)/N);
            if(dir>0 && ((1-sq(x)/m).l<la || x>4.5))break;
            Data q=s.make(z,x);
            if(!acc.test(res,p,q,dir)){
                return false;
            }
            acc.add(q);
            if(dir<0 && x==0.)break;
        }
        if(dir<0 && z.y < -l.y)return false;
        if(dir>0){
            if(acc.count==0)return false;
            I tail=sqarea(z.s2,m+1)*r.root/((m+1)*z.x/r.root);
            if(m<=14) tail=vol(m,z.x/r.root,rt(z.s2))*r.root;
            // f is constant on the rest of the lower tail.
            I d=rt(1-I(la)); // cos at the cutoff
            I T0=2*I(x0)*rt(r.e[b].S)/m+r.e[a].H*(r.e[b].S-la);
            I excess=1/r.root + d/rt(la)*r.root*(z.s2-la)-T0;
            require(z.s2.l>=la);
            I loss=tail*excess;
            I base=p.C*acc.u+p.D*acc.g;
            I T=acc.t-loss+p.U*I(min(0.,base.l),0.);
            I slopes=hull(acc.g/(acc.u+tail),(acc.g+p.E*p.U)/(acc.u+p.U+tail));
            if(!res.update(slopes,(T/sq(acc.u+p.U+tail)).l,dir)){
                return false;
            }
        }
    }
    return true;
}
}

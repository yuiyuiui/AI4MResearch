#pragma once
#include "areas.h"
#include <array>
// Scale angular volumes by sqrt(m) everywhere.
namespace green {
inline I sn(I x){
    require(x.l>=-1e-12 && x.h<1.571);
    I f=1;
    for(int j=16;j>0;j--)f=1-f*sq(x)/(2*j*(2*j+1));
    return meet(x*f+I(-1.e-28,1.e-28),{0,1});
}
inline I halfmass(int m,I u){ // mass from 0 to u on S^m
    I t=rt(pos(1-sq(u))),half=hemi(m-1);
    return (half-vol(m-1,u,t))/(2*half);
}
struct Kernel{
    int m,L,F,Z;
    I M,root,half,ht;
    vector<double> Tab,wu,wz,sn0;
    struct Row{vector<double> y,v;};
    vector<Row> rows;
    Kernel(int m,int factor=1):m(m),L(2048*factor),F(240*factor),Z(160*factor),M(rt(m)*hemi(m)),root(rt(m)),half(hemi(m-1)),ht(hemi(m-2)),
      Tab(3*L+1),wu(2*Z),wz(Z),sn0(F+1),rows(3*L+1){
        for(int i=0;i<=3*L;i++){
            I t=I(i)/L,s=1/rt(1+sq(t));
            Tab[i]=(root*vol(m,s*t,s)).mid();
        }
        for(int i=0;i<=3*L;i++){
            I t=I(i)/L,s=1/rt(1+sq(t)),u=root*vol(m,s*t,s);
            require(u.h-u.l<1e-8);
        }
        auto weights=[&](int mm,vector<double>& w){
            for(int i=0;i<(int)w.size();i++){
                I a=I(i)/(int)w.size(),b=I(i+1)/(int)w.size();
                w[i]=(sqarea(pos(1-sq(a)),mm)-sqarea(pos(1-sq(b)),mm)).h;
            }
        };
        weights(m,wu);weights(m-1,wz);
        for(int j=0;j<=F;j++) {
            I sj=sn(circ()*j/(2*F));
            require(sj.h-sj.l<1.e-8);
            sn0[j]=sj.h;
        }
    }
    I value(I q) const{
        require(q.h<10000);
        int a=max(0,int(q.l*L)),b=max(0,int(q.h*L)+1);
        if(q.h>2.998){
            if(q.l>=2.9)return {0, (root*pw(1/rt(1+sq(q.l)),m+1)/((m+1)*q.l/rt(1+sq(q.l)))).h};
            b=3*L+1;
        }
        return {b>3*L?0.:max(0.,lo(Tab[b]-1.e-8)),a>3*L?M.h:hi(Tab[a]+1.e-8)};
    }
    double cap(I v,I J,I gamma) const{
        I f=v/M;
        auto check=[&](double d){
            I c=rt(pos(1-sq(d))),delta=arc(c,d);
            I need=f-delta/circ();
            if(need.l<=0)return false;
            if(need.l>.5)return true;
            double a=0,b=1;
            for(int j=0;j<15;j++){
                double t=(a+b)*.5;
                if(halfmass(m,t).h<need.l)a=t;else b=t;
            }
            I B=1+gamma*(M-J);
            if(J.h>0){
                int l=0,r=3*L;
                while(l<r){
                    int i=(l+r)/2;
                    if(Tab[i]+1e-7<J.l)r=i;else l=i+1;
                }
                if(!(Tab[l]+1e-7<J.l))return false;
                I z=pw(1/rt(1+sq(I(l)/L)),m+1);
                B=min(B.l,(z*M/J).l);
            }
            I nu=0;
            for(int i=0;i<2*Z;i++){
                I h=value(c/d*i/(2*Z));
                nu=nu+wu[i]*pos(h-J);
            }
            I needZ=1-sqarea(1-sq(a),m);
            return ((needZ*B-d-gamma*nu).l>0 || (needZ*(1+gamma*M)-d-gamma*(nu+J)).l>0);
        };
        double l=0,r=1;
        for(int j=0;j<12;j++){
            double a=(l+r)*.5;
            if(check(a))l=a;else r=a;
        }
        return l;
    }
    // For the reflected kernel integrate its positive z weight explicitly.
    double reflected(I mul,I J){
        require(mul.h<10000);
        int ix=max(0,(int)(mul.h*L)+1);
        if(ix>3*L){
            int idx=max(0,int(2.998*Z/mul.h));
            while(idx>0 && (mul*idx/Z).h>2.998)idx--;
            I val=sqarea(pos(1-sq(I(idx)/Z)),m-1)*(M-J);
            for(int i=0;i<idx;i++){
                I u=value(mul*(i+1)/Z);
                val=val+wz[i]*pos(M-max(u.l,J.l));
            }
            return val.h;
        }
        Row& r=rows[ix];
        if(r.y.empty()){
            r.y.resize(Z);r.v.resize(Z+1);
            I tmp=0;
            for(int i=0;i<Z;i++){
                double h=max(0.,lo(Tab[(ix*(i+1)+Z-1)/Z]-1e-8));
                r.y[i]=i?min(h,r.y[i-1]):h;
                tmp=tmp+wz[i]*pos(M-r.y[i]);
                r.v[i+1]=tmp.h;
            }
        }
        int a=0,b=Z;
        while(a<b){
            int j=(a+b)/2;
            if(r.y[j]>J.l)a=j+1;else b=j;
        }
        return (I(r.v[a])+sqarea(pos(1-sq(I(a)/Z)),m-1)*(M-J)).h;
    }
    vector<double> W;
    void build(){
        W.resize(F+1);
        for(int j=0;j<=F;j++){
            I a=circ()*j/(2*F);
            I u=vol(m-1,sn(circ()*(F-j)/(2*F)),sn(a))/(2*half);
            require(u.h-u.l<1.e-7);
            W[j]=u.mid();
        }
    }
    double norm(double d,I J,I alpha){
        if(!W.size())build();
        I mu=(1-alpha)*(m+1)/m/(2*half);
        I ans=0;
        I fac=2*rt(pos(1-sq(d)))/d;
        for(int j=0;j<F;j++){
            I w=I(W[j]-1e-6,W[j+1]+1e-6);
            I part=mu*pw(I(max(0.,sn0[j]-1.e-6),sn0[j+1]),m);
            I B=ab(1-w-part)+ab(w-part);
            ans=ans+B*reflected(fac*sn0[j+1],J);
        }
        return (ans*circ()/(2*F)/(2*(m-1)*ht)/root).h;
    }
};
}

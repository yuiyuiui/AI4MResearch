#pragma once
#include "end.h"
// Corner variables b=a+t, h=t/b, v=s/b, k=F/b.
inline I Wspan(I q,I s,int sign){
    int i=cell(q.l,qs,nq),j=cell(s.l,ts,nt);
    I z(INF,-INF);
    for(int u=i;u<nq-1&&qs[u]<=q.h;++u)
        for(int w=j;w<nt-1&&ts[w]<=s.h;++w){
            I x=meet(q,I(qs[u],qs[u+1])),y=meet(s,I(ts[w],ts[w+1]));
            z=hull(z,tab(x,y,sign,u,w).w);
        }
    assert(z.l>0&&z.h<1.6);
    return z;
}
inline I src(I q,I s){return hull(Wspan(q,s,-1),Wspan(q,s,1));}
inline I Vprec(I d,I y,I k){
    I raw=Vbound(d,y,k);
    if(y.l<1.e-4||y.h<.25*max(d.mig(),k.l))return raw;
    I D=ab(d)/y,F=pos(k/y);
    if(D.h>100||F.h>100)return raw;
    auto z=[](double u,double w){return primitive(u,1,w)-base(u,w);};
    I peak=root(sq(D.l)+.5);
    double lo=min(z(D.h,F.l),z(D.h,F.h));
    double hi=max(z(D.l,F.l),z(D.l,F.h));
    if(peak.l<=F.h&&peak.h>=F.l)hi=max(hi,z(D.l,peak.mid()));
    I ans=meet(raw,(I(lo,hi)+sym(1.e-9))/y);
    assert(ans.l<=ans.h);
    return ans;
}
inline I leftH(I h,I v,I k){
    // (U(h−v)−U(−v)+U(1+v)−U(1−h+v))/h
    if(v.l>h.h){
        I z=sq(k)+v*(1-h+v);
        I fac=k/I((z-h).l,z.h);
        I a=-2*fac*atanratio(pos(fac*I((1-h).l,(1+h).h)));
        if(h.h<.003||v.l>4)return a;
        I refined=0;
        for(int j=0;j<4;j++){
            I u=I(j*.25,(j+1)*.25)*h;
            I d=k/((v-u)*(v+1-h+u)+sq(k));
            refined=refined-.5*d*(1-h+(2*j+1)*.25*h)*atanratio(pos(d*(1-h+2*u)));
        }
        return meet(a,refined);
    }
    I u(0,h.h);
    I mm=grad0(u-v,k)+grad0(1-h+v+u,k);
    if(h.l<=0||v.l<=0)return mm;
    double H=h.mid(),V=v.mid(),K=k.mid(),l=1-H+V;
    assert(K<=16&&V<=8&&H>0);
    double c=(base(H-V,K)-base(V,K)+base(1+V,K)-base(l,K))/H;
    I dh=grad0(h-v,k)+grad0(1-h+v,k);
    I dv=-grad0(h-v,k)-grad0(v,k)+grad0(1+v,k)-grad0(1-h+v,k);
    I den=(sq(h-v)+sq(k))*(sq(1+v)+sq(k));
    if(den.l<=0)return mm;
    I dk=logb(den/((sq(v)+sq(k))*(sq(1-h+v)+sq(k))));
    return meet(mm,I(c)+((dh-c)*(h-H)+dv*(v-V)+dk*(k-K)+sym(1.e-10))/h);
}
inline I closepair(I h,I w,I y,I v,I k){
    I hx=leftH(h,v,k);
    I V=Vprec(h-v,y,k)+Vprec(1+v,y,k);
    return hx+w*V;
}
inline I vnear(I b,I h,I q,I w,I y,int n,int nf){
    I res=0;
    double r=0;
    for(int j=1;j<=n;j++){
        double l=r;r=8.*j*j/(double(n)*n);
        assert(r>l);
        I v(l,r),s=pos(b*v);
        I k=pos(root(v*(1-h+v)*(1-s)*q)*src(q,s));
        I z(INF,-INF);
        if(l==0&&h.l==0){
            // y or F gives a denominator. h<=.5 implies F>=.25 sqrt(v).
            assert(h.h<=.5&&src(q,s).l>.5&&q.l>.9&&s.h<.1);
            z=sym(6.284)+w*(I(0,(14.4/root(r)).h)+Vbound(1+v,y,k));
        }else{
            double K=k.l;
            for(int i=1;i<=nf;++i){
                double L=K; K=i==nf?k.h:k.l+(k.h-k.l)*i/nf;
                assert(L<=K);
                I u=closepair(h,w,y,v,I(L,K));
                assert(std::isfinite(u.l)&&std::isfinite(u.h)&&u.l<=u.h);
                z=hull(z,u);
            }
        }
        res=res+z*(I(r)-l);
    }
    return res;
}
// v>=8, r=1/v. k=F/s. Result is multiplied by v.
inline I farpair(I h,I w,I y,I r,I k){
    I z=1+(1-h)*r+sq(k);
    I fac=k/I((z-h*sq(r)).l,z.h);
    I horizontal=-2*fac*atanratio(pos(fac*r*I((1-h).l,(1+h).h)));
    I V=Vbound(1-h*r,y*r,k)+Vbound(1+r,y*r,k);
    return horizontal+w*V;
}
inline I farcell(I b,I h,I q,I w,I y,I s,int nf){
    I r=meet(b/s,I(0,.125));
    if(r.l>r.h)return 0;
    I k=pos(root((1+(1-h)*r)*(1-s)*q)*src(q,s));
    double K=k.l;
    I z(INF,-INF);
    for(int i=1;i<=nf;i++){
        double L=K;K=i==nf?k.h:k.l+(k.h-k.l)*i/nf;
        assert(L<=K);
        I u=farpair(h,w,y,r,I(L,K));
        z=hull(z,u);
    }
    return z;
}
inline I vfar(I b,I h,I q,I w,I y,int nf){
    assert(b.l>0);
    double l=b.l*8;
    I sum=0;
    while(l<1){
        double r=min(1.,l*1.036);
        I s(l,r),u=farcell(b,h,q,w,y,s,nf);
        if(l<b.h*8)u=hull(u,0);
        sum=sum+u*logb(I(r)/l);
        l=r;
    }
    return sum;
}
inline I Bspan(I q,int n,int nf){
    I total=0;
    for(auto p:panels(q,n)){
        I f=p.f,v(INF,-INF);
        double F=f.l;
        for(int i=1;i<=nf;i++){
            double L=F;F=i==nf?f.h:f.l+(f.h-f.l)*i/nf;
            assert(L<=F);
            v=hull(v,endterm(q,p.s,I(L,F)));
        }
        total=total+v*(I(p.s.h)-p.s.l);
    }
    return q*total;
}
inline double tip(I b,I h,int sign,I B,int n,int nf,bool verbose=false){
    I t=meet(pos(h*b),I(0,.001));
    I q=meet(inv(1+b*(1-h)),I(.98,1));
    if(q.l>q.h||t.l>t.h)return 10;
    I w=sq(Wspan(q,t,sign))*q*(1-t);
    I y=root(h*w);
    I ne=vnear(b,h,q,w,y,n,nf),fa=vfar(b,h,q,w,y,nf);
    I rot=(1+w)*B;
    if(verbose){show("w",w);show("near",ne);show("far",fa);show("rot",rot);puts("");}
    return (sign*(ne+fa-rot)).l;
}

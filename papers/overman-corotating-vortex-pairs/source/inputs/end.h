#pragma once
#include "mid.h"
// V(d,Y,F) = [U(d,Y,F)-U(d,0,F)]/Y^2, positive.
inline I Vbound(I d,I y,I f,double alt=INF){
    I z=sq(d)+sq(f),h=sq(y);
    if(z.l<=0)return I(0,max(f.l,y.l)>0?min(alt,up(1.80/max(f.l,y.l))):alt);
    I A=f/z,B=f/(z+h);
    double top=max(f.l,y.l)>0?min(alt,up(1.80/max(f.l,y.l))):alt;
    if(z.l>h.h){
        double v=(2*y*f/(z+h)).h;
        if(v<1){
            I u=sq(v);
            I mult=1+u/3+sq(u)/(5*(1-u));
            top=min(top,(A*mult).h);
        }
    }
    // Convexity of the reciprocal gives the following integral averages.
    I minb=f/(z+h*.5);
    double lo=max(0.,max(B.l,minb.l));
    assert(lo<=top);
    return I(lo,top);
}
inline I atanratio(I z){
    assert(z.l>=0);
    return {max(0.,z.h>1.e-6?dn((at(z.h,1)-5.e-14)/z.h):.999999999999),
        min(1.,z.l>1.e-6?up((at(z.l,1)+5.e-14)/z.l):1.)};
}
inline I leftx(I q,I t,I s,I f){
    // Mean in 0<u<t of [X(u-s)+X(a+u+s)]/(1-q+qt).
    I e=1-q*(1-t),u(0,t.h);
    I d=1+q*(s+u-1);
    if(s.l>t.h){
        I k=f/(d*(s-u)+q*sq(f));
        I z=pos(k*(1-q+2*q*u));
        I b=-2*k*atanratio(z);
        return meet(b,(grad0(u-s,f)+grad0(d,pos(q*f)))/e);
    }
    return (grad0(u-s,f)+grad0(d,pos(q*f)))/e;
}
inline I rightx(I q,I t,I s,I f){
    I u(t.l,1);
    return -(grad0(u-s,f)+grad0(1+q*(u+s-1),pos(q*f)))/(t*(1-q*(1-t)));
}
inline I endpiece(bool left,I q,I t,I w,I y,I s,I f,double alt){
    I d=1+q*(t+s-1),e=1-q*(1-t);
    I H=left?leftx(q,t,s,f)/(1-t):rightx(q,t,s,f);
    I V=Vbound(t-s,y,f,alt)+q*Vbound(d,pos(q*y),pos(q*f));
    I factor=left?-inv(1-t)-q*sq(w):(1+q*t)/(t*e)-q*sq(w);
    return H+sq(w)*V+factor*endterm(q,s,f);
}
inline I endcheck(bool left,I q,I t,int sign,int n,int nf){
    I w=tab(q,t,sign).w, y=root(G(q,t))*w;
    I result=0;
    for(auto p:panels(q,n)){
        I s=p.s,f=p.f;
        double alt=INF;
        if(s.l==0&&left){
            assert(q.h<1);
            alt=(3.6/(root(s.h*(I(1)-s.h)*(1-q))*tab(q,s,-1).w)).h;
        }
        if(s.h==1&&!left){
            alt=(3.6/(root(I(s.l)*s.l*(I(1)-s.l))*tab(q,s,-1).w)).h;
        }
        I total(INF,-INF);
        double r=f.l;
        int parts=std::isfinite(alt) ? 1 : nf;
        for(int j=1;j<=parts;j++){
            double b=j==parts?f.h:f.l+(f.h-f.l)*j/parts;
            assert(b>=r);
            I z=endpiece(left,q,t,w,y,s,I(r,b),alt);
            assert(std::isfinite(z.l)&&std::isfinite(z.h)&&z.l<=z.h);
            total=hull(z,total);
            r=b;
        }
        result=result+total*(I(s.h)-s.l);
    }
    return sign*result;
}

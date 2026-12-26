#pragma once
#include "tube.h"
struct Piece {
    I s,f;
    double m,len;
};
vector<Piece> panels(I q,int n){
    vector<Piece> v;
    double b=0;
    for(int i=1;i<=n;i++){
        double a=b;
        b=i==n?1:pow(sin((pi*.5*i)/n),2);
        assert(b>a);
        I s(a,b);
        v.push_back({s,pos(band(q,s)),s.mid(),b-a});
    }
    return v;
}
// Linear primitive with the -2f term dropped.
inline double primitive(double d,double y,double f){
    d=abs(d);
    assert(f>=0&&f<=101&&y>=0&&y<=2&&d<=10005);
    double a=f+y,b=f-y;
    auto term=[d](double v){return v==0?0.:.5*v*lg(d*d+v*v)+std::copysign(d*at(abs(v),d),v);};
    return term(a)+term(b);
}
inline double base(double d,double f){
    d=abs(d);
    assert(f>=0&&f<=101&&d<=10005);
    return f==0?0.:f*lg(d*d+f*f)+2*d*at(f,d);
}
inline I xgrad(I d,I y,I f){
    // Derivative in d, argument from [d²+y²−f²]+i 2df
    I r=pos(2*ab(d)*f),b=sq(d)+sq(y)-sq(f);
    double lo=dn(at2(b.h>=0?r.l:r.h,b.h)-5.e-14);
    double hi=up(at2(b.l>=0?r.h:r.l,b.l)+5.e-14);
    if(b.l<=0&&r.l==0)hi=3.141592653589794;
    if(d.l>0||d.h<0){
        I w=ab(d);
        I z=meet(I(lo,hi),ang(f-y,w)+ang(f+y,w));
        return d.l>0?z:-z;
    }
    return sym(hi);
}
inline I ygrad(I d,I y,I f,double len){
    // Average over one s interval. Used only with d=t−s or d=t+a+s.
    I r=sq(d)+sq(f-y), v=pos(4*f*y);
    I val=.5*logb(1+v/I(max(1.e-122,r.l),max(1.e-122,r.h)));
    I u=I(len)*.49999999999999;
    double top=(1+.5*logb(1+I(v.h)/sq(u))).h;
    return {max(0.,val.l),r.l>1e-120?min(val.h,top):top};
}
struct Center{
    double t,q,a,y,r,s,d,dx;
    double val(double f)const{
        return primitive(d,y,f)+primitive(dx,y,f)-
                ((1-r)*(base(s,f)+base(a+s,f))+r*(base(1-s,f)+base(1+s+a,f)));
    }
    I deriv(I f)const{
        I d1=I(t)-s,d2=I(t)+a+s;
        I f2=sq(f),h=sq(y);
        I L0=logb(sq(s)+f2)+logb(sq(I(a)+s)+f2);
        I L1=logb(sq(I(1)-s)+f2)+logb(sq(I(a)+s+1)+f2);
        auto pair=[&](I w){return .5*logb((sq(w)+sq(f-y))*(sq(w)+sq(f+y)));};
        I kd=pair(d1)+pair(d2)-(I(1)-r)*L0-r*L1;
        I base= t<.5?I(0):I(1),T=(t-base)*(I(a)+t+base);
        I s1=base-s,s2=base+s+a;
        auto vert=[&](I w){
            I d2=sq(w),g=d2+f2;
            if(g.l<=1.e-20)return I(-INF,INF);
            I z=1+h*(2*(d2-f2)+h)/sq(g);
            if(z.h<=0)return I(-INF,INF);
            return .5*logb(z);
        };
        I L=1+T*(T+2*(f2+s1*s2))/((sq(s1)+f2)*(sq(s2)+f2));
        I k=logb(L)+vert(d1)+vert(d2)-(r-base)*(L1-L0);
        I result=meet(k,kd);assert(result.l<=result.h);return result;
    }
    I slope(I S,I f)const;
    double low(double l,double h,int sign,int k,double vl,double vh)const{
        I df=deriv(I(l,h))*double(sign);
        if(df.l>=0)return vl;
        if(df.h<=0)return vh;
        double b=min(vl,vh);
        if(k<=0||min(-df.l,df.h)*(h-l)<1.e-3*min(sq(t).h,1.-t)){
            return dn(b-up(min(-df.l,df.h)*up(h-l)));
        }
        double m=(l+h)*.5,vm=sign*val(m);
        return min(low(l,m,sign,k-1,vl,vm),low(m,h,sign,k-1,vm,vh));
    }
    double minval(I f,int sign,int k)const{
        return low(f.l,f.h,sign,k,sign*val(f.l),sign*val(f.h));
    }
};
inline I grad0(I d,I f){
    if(d.l>=0)return 2*aa(f,d);
    if(d.h<=0)return -2*aa(f,-d);
    return sym(3.141592653589794);
}
inline I Center::slope(I S,I f)const{
    I w=I(t)-S,v=I(t)+a+S;
    I D0=grad0(S,f)+grad0(a+S,f),D1=-grad0(1-S,f)+grad0(1+S+a,f);
    I raw=-xgrad(w,y,f)+xgrad(v,y,f)-(I(1)-r)*D0-r*D1;
    if(t>.22&&t<.8)return raw;
    I f2=sq(f),h=sq(y);
    auto vert=[&](I d){
        I d2=sq(d);
        I z=aa(pos(2*ab(d)*f*h),sq(d2+f2)+(d2-f2)*h);
        if(d.l<=0&&d.h>=0)return sym(z.mag());
        return d.h<0?z:-z;
    };
    I u=t<.5?I(0):I(1),delta=I(t)-u;
    if((t<.5&&t>=S.l)||(t>=.5&&t<=S.h))return raw;
    I n=ab(delta)*f*(a+2*S)*(I(a)+t+u);
    I den=(w*(u-S)+f2)*(v*(a+u+S)+f2)+sq(delta*f);
    if(den.l<=0)return raw;
    I horizontal=(t<.5?2.:-2.)*aa(pos(n),den);
    I z=horizontal-vert(w)+vert(v)-(r-u)*(D1-D0);
    return meet(raw,z);
}
inline I endterm(I q,I s,I f){
    // U(1)-U(0), enclosed by center + derivative bounds.
    double sm=s.mid(), fm=f.mid(),qm=q.mid(),a=1/qm-1;
    I d=1-s,e=1-q*(1-s);
    double b=base(1-sm,fm)-base(sm,fm);
    I res=I(b)+sym(1.e-11)+(s-sm)*(-grad0(d,f)-grad0(s,f));
    auto change=[&](I r){
        I z=logb(sq(1-s)+sq(r))-logb(sq(s)+sq(r));
        return z;
    };
    if(s.l>0&&s.h<1)res=res+(f-fm)*change(f);
    else res=sym(4);
    // image term, integrate gradient in t. Use a point enclosure for q away from zero.
    if(q.l<.05){
        return res+2*aa(pos(q*f),pos(1+q*(I(0,1)+s-1)));
    }
    I g=pos(inv(q)-1+s);
    if(g.l<=0)return res+I(0,3.141592653589794);
    assert(f.h<=1);
    I m=I(base(a+1+sm,fm)-base(a+sm,fm))+sym(1.e-10);
    return res+m+(g-(I(a)+sm))*(grad0(g+1,f)-grad0(g,f))+(f-fm)*logb(1+(2*g+1)/(sq(g)+sq(f)));
}
struct Grad{I x,Y,hq;};
inline Grad gradients(I q,I t,I y,Piece p){
    I s=p.s,f=p.f,d=t-s,e=1+q*(t+s-1);
    I selfx=xgrad(d,y,f),selfy=ygrad(d,y,f,p.len);
    I r=t*(1-q*(1-t))+q*sq(y);
    I g=pos(1-q*(1-s)),g1=1+q*s, fq=pos(f*q), f2=sq(fq);
    I imagex=xgrad(e,pos(q*y),fq);
    I imagey=.5*logb(1+4*f*y*sq(q)/(sq(e)+sq(q)*sq(f-y)));
    if(q.l<.02){
        auto ratio=[&](I z){
            I w=sq(z*sq(q)); return z*I((1-w/3).l,1);
        };
        I loss=2*ratio(f/(g*g1+f2));
        I off=t.h<=.55?2*ratio(f*t/(g*e+f2))-r*loss:
                   -2*ratio(f*(1-t)/(g1*e+f2))+(1-r)*loss;
        I lift=ratio(2*e*fq*sq(y)/(sq(sq(e)+f2)+(sq(e)-f2)*sq(q*y)));
        return {selfx+imagex,selfy+imagey,lift+off};
    }
    I hq=((1-r)*grad0(g,fq)+r*grad0(g1,fq)-imagex)/sq(q);
    I lift=aa(pos(2*e*fq*sq(q*y)),sq(sq(e)+f2)+(sq(e)-f2)*sq(q*y));
    I loss=2*aa(pos(f*sq(q)),g*g1+f2);
    I off=t.h<=.55?2*aa(pos(f*sq(q)*t),g*e+f2)-r*loss:
                   -2*aa(pos(f*sq(q)*(1-t)),g1*e+f2)+(1-r)*loss;
    hq=meet(hq,(lift+off)/sq(q));
    if(d.h<0){
        auto pair=[&](I F){
            I X=s-t;
            I n=1-q+2*q*t;
            I den=e*X+sq(F)*q;
            I z=ang(F*n,den);
            return -z;
        };
        I paired=pair(f+y)+pair(f-y);
        I val=meet(selfx+imagex,paired);
        assert(val.l<=val.h);
        return {val,selfy+imagey,hq};
    }
    return {selfx+imagex,selfy+imagey,hq};
}
struct Check {
    double m,dt,dq,w;
};
inline Check check(I q,I t,int sign,const vector<Piece>&v,int dep,bool verbose=false){
    auto z=tab(q,t,sign);
    I h=G(q,t),y=root(h)*z.w;
    assert(h.l>0);
    I ht=(1-2*t)*(1-q*(1-t))+q*t*(1-t);
    I hq=-t*sq(1-t);
    I yt=root(h)*z.wt+.5*ht*z.w/root(h),yq=root(h)*z.wq+.5*hq*z.w/root(h);
    double Q=q.mid(),T=t.mid();
    I cy=root(G(Q,T))*tab(Q,T,sign).w;
    double Y=cy.mid(),a=1/Q-1,r=T*(1-Q*(1-T))+Q*Y*Y;
    I fixed=0,ax=0,ay=0,aq=0,B=0;
    assert(y.l>0&&y.h<=1&&Q>=1e-4&&Y>0&&cy.width()<1.e-12);
    for(auto p:v){
        I s=p.s,f=p.f;
        assert(f.l>=0&&f.h<=1&&p.len>0);
        double m=p.m;
        Center c{T,Q,a,Y,r,m,T-m,T+m+a};
        double baseval=c.minval(f,sign,dep);
        I slope=c.slope(s,f);
        assert(slope.l<=slope.h);
        I width=I(s.h)-s.l;
        // Enclose the integral of the first-order s error with sign cancellation.
        I err=width*(.125*slope.width())+sym(2.e-11);
        fixed=fixed+width*(baseval-err);
        auto u=gradients(q,t,y,p);
        ax=ax+u.x*width;ay=ay+u.Y*width;aq=aq+u.hq*width;
        B=B+endterm(q,s,f)*width;
    }
    I dx=ax-(1+q*(2*t-1))*B,dy=ay-2*q*y*B;
    I rt=dx+dy*yt,rq=aq+(t*(1-t)-sq(y))*B+dy*yq;
    if(verbose){
        show("fixed",fixed);show("B",B);show("X",dx);show("Y",dy);show("T",rt);show("Q",rq);puts("");
    }
    I et=rt*(t-T),eq=rq*(q-Q);
    double m=(fixed+sign*(et+eq)-sym(1.e-9)).l;
    assert(std::isfinite(m)&&h.mid()>0&&rt.l<=rt.h&&rq.l<=rq.h);
    return {m/h.mid(),et.mag()/h.mid(),eq.mag()/h.mid(),fixed.l/h.mid()};
}


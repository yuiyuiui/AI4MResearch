#pragma once
#include "tip.h"
inline I height_factor(I u){
    width_scale=(u.l>=.004 && u.h<=.997)?.45:1.;
    return src(1,u);
}
inline I basis(I u){
    constexpr double nodes[]={0,.025,.05,.1,.2,.3,.4,.5,.6,.75,.9,1};
    constexpr double coef[]={.265,.28,.35,.46,.64,.76,.85,.91,.96,1.,1.025,1.135};
    auto val=[&](double x){
        int j=cell(x,nodes,12);
        return coef[j]+(I(coef[j+1])-coef[j])*(I(x)-nodes[j])/(I(nodes[j+1])-nodes[j]);
    };
    return I(val(u.l).l,val(u.h).h);
}
inline I weight(I u){
    I p=u*root(1-u)*basis(u);
    I e=.02*u;return I(max(.00018,max(e.l,p.l)),max(.00018,max(e.h,p.h)));
}
inline I logr(I z){
    auto val=[](double w){
        if(abs(w)<.0002)return 1-I(w)*.5+sq(w)/3+sym(2.1e-12);
        return (w>=0?1.:-1.)*logb(1+I(w))/abs(w);
    };
    assert(z.l>-1);
    return I(val(z.h).l,val(z.l).h);
}
inline I Ys(I d,I y,I f){
    I r=sq(d)+sq(y-f);
    assert(r.h>0);
    I a=4*f/r.h;
    return .5*a*logr(a*y);
}
inline I gradY(I d,I y,I F){
    double c=min(Ys(d,y,F.l).l,Ys(d,y,F.h).l);
    return I(max(0.,c));
}
struct Urow{
    I t,W,J,T,y,y2,rho,wt;
    Urow(I t_,I w_):t(t_),W(w_){
        T=sq(t);J=T*(1-t);y2=J*sq(W);y=root(y2);
        rho=T+y2;wt=weight(t);
    }
    I Knorm(I s,I f,I A,I C,I L0,I L1)const{
        I raw=(.5*(A+C)-(1-rho)*L0-rho*L1)/J;
        if(t.l>.34&&t.h<.75)return raw;
        I U=sq(s)-sq(f),X=sq(W);
        I R=t.l>.65?-(1+t)/T:inv(1-t);
        I base=t.l>.65?I(1):I(0);
        I M=t.l>.65?(sq(1-s)+sq(f))*(sq(1+s)+sq(f)):sq(sq(s)+sq(f));
        if(M.l<=0)return raw;
        I a=R-X,c2=4*T*X;
        I alpha=(J*sq(a)-c2-2*(U-base)*a)/M;
        I beta=2*(J*a-(U-base))/M;
        I z=2*alpha+J*sq(alpha)+c2*sq(beta);
        if((J*z).l<=-.92)return raw;
        I tighter=.5*z*logr(J*z)-(R+X)*(L1-L0);
        I z0=meet(tighter,raw);
        assert(z0.l<=z0.h);
        return z0;
    }
    double bound(I s,I F,I ws,I B,double len)const{
        I d=t-s,e=t+s;
        I C1=sq(d)+sq(y-F),C2=sq(e)+sq(y-F);
        I A=logb(sq(d)+sq(y+F))+logb(sq(e)+sq(y+F));
        I L0=2*logb(sq(s)+sq(F));
        I L1=logb(sq(1-s)+sq(F))+logb(sq(1+s)+sq(F));
        I correction=0;
        if(s.l==0){
            L0.l=(4*logb(I(s.h))).l;
            correction=correction+4*ab(1-rho);
        }
        if(s.h==1){
            L1.l=(2*logb(1-I(s.l))+logb(sq(1+s))).l;
            correction=correction+2*rho;
        }
        I gain=gradY(d,y,F)+gradY(e,y,F);
        double cut=sq(I(len)*.499999999).l;
        if(sq(d).l<cut){
            C1.l=max(C1.l,cut);
            correction=correction+1;
        }
        I C=logb(C1)+logb(C2);
        I K=correction.h>0?(.5*(A+C)-(1-rho)*L0-rho*L1)/J:Knorm(s,F,A,C,L0,L1);
        I loss=(ab(K)*J+correction)*ws/(wt*y);
        double estimate=(gain-2*B-loss).l;
        if(s.l<=0||s.h>=1)return estimate;
        I a=ws/wt;
        if(a.h<.25||a.l>2.1)return estimate;
        I ref=L0+rho*(L1-L0);
        ref=meet(ref,(1-rho)*L0+rho*L1);
        I v=I(min((A-ref).l,(ref-C).l));
        I Y(.5*(A-C));if(correction.h==0)Y.l=max(Y.l,(gain*y).l);
        I term=((1-a)*Y+a*v-a*correction)/y-2*B;
        return max(estimate,term.l);
    }
};
struct Element{I F,B;};
struct Stripe{I s,ws;vector<Element> parts;};
struct Mesh{
    vector<Stripe> stripes;
    Mesh(int n,int nf){
        double a=0;
        auto append=[&](double b){
            if(b==a)return;
            assert(b>a);
            I s(a,b);
            I F=pos(s*root(1-s)*height_factor(s));
            Stripe row{s,weight(s),{}};
            double lo=F.l;
            for(int i=1;i<=nf;i++){
                double hi=i==nf?F.h:F.l+(F.h-F.l)*i/nf;
                I f(lo,hi);assert(hi>=lo);
                row.parts.push_back({f,endterm(1,s,f)});
                lo=hi;
            }
            stripes.push_back(row);
            a=b;
        };
        vector<double> pts;
        for(int i=1;i<n;i++)pts.push_back(pow(sin(.5*pi*i/n),2));
        for(double r=0x1p-48;r<.02;r*=1.20){
            pts.push_back(r);pts.push_back(1-r);
        }
        pts.push_back(.004);pts.push_back(.997);pts.push_back(1);
        std::sort(pts.begin(),pts.end());
        for(auto b:pts)append(b);
    }
    double test(I t,I w)const{
        Urow row(t,w);I z=0;
        for(auto &p:stripes){
            double l=INF;
            for(auto &u:p.parts){
                double val=row.bound(p.s,u.F,p.ws,u.B,p.s.h-p.s.l);
                assert(std::isfinite(val));l=min(l,val);
            }
            z=z+(I(p.s.h)-p.s.l)*l;
        }
        return z.l;
    }
};


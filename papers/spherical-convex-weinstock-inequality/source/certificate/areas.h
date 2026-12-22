#pragma once
#include "bounds.h"
inline I sqarea(I S,int m){return pw(rt(S),m);}
struct Setup: Radial {
    int endR,endT,lowerR;
    I lin,loss;
    static constexpr double empty=std::numeric_limits<double>::infinity();
    // Upper range supplied by tangent bound or small ball.
    static double limit(int m){ return m<=7?1.90:m<=8?2.00:m<=10?2.12:m<=12?2.23:m<=15?2.32:m<=20?2.43:m<=30?2.54:m<=40?2.61:m<=70?2.70:2.80; }
    static double xmax(int m){return min(std::sqrt(m*.55),4.02)>limit(m)+.20?min(std::sqrt(m*.55),4.02):limit(m)+.20;}
    Setup(int m,int N):Radial(m,N,xmax(m)),endR(int(limit(m)*N)),endT(endR+int(.16*N)),lowerR(m>=40?int(1.2*N):0){
        lin=I(2)/((m+2)*M);
        I z=(1-rt(1-m*sq(lin)))/2;
        loss=lin*root*sqarea(z,m+1)/((m+1)*rt(1-z))-2*sqarea(z,m+2)/(m+2);
    }
    // Tangent at R. The inactive region can have a minimum only at
    // sin^2 r = (1-sqrt(1-4b^2))/2 for b=(1+k/2)CS, or at its right edge.
    bool tangent(int i,I k){
        I x=hull(e[i].x,e[i+1].x),S=hull(e[i].S,e[i+1].S),s=rt(S);
        I P=hull(e[i].A,e[i+1].A),u=hull(U[i],U[i+1]),phi=k*S/m;
        I lam=S-phi,L=(2+k)*x*s/m;
        if(((m+2)*(1-2*S)+m-k).l<=0 || (W[i]-2-k).l<=0)return false;
        if((1-lam-P*phi-L*(M-u)).l<=0)return false;
        I disc=1-m*sq(L);
        if(disc.h<=0 || S.h<=.5)return true;
        I Z=meet(pos((1-rt(pos(disc)))/2),{0,.5});
        if(Z.l>lam.h)return true;
        I uz=root*sqarea(Z,m+1)/((m+1)*rt(1-Z));
        I B=2*(sqarea(Z,m+2)-sqarea(lam,m+2))/(m+2);
        return (B-P*phi+L*(u-uz)).l>0;
    }
    void outer(){
        require(endT<top && ((e[top].x.l>=4)||(e[top].S.h<.5)));
        require(W[endR].l>2 && W[top].l>2 && hemi(m).h<.5);
        for(int i=endR;i<top;i++){
            if(e[i].x.l>=4 || e[i].S.h<=.5)break;
            if(!tangent(i,I(3)/10) && !tangent(i,I(1)/2) && !tangent(i,I(1)/5) && !tangent(i,0)){
                std::printf("tangent FAIL m=%d x=%.8g\n",m,e[i].x.mid()); throw std::runtime_error("outer");
            }
        }
        for(int i=lowerR;i<endR;i++) if(!excluded(i,endT)){
            std::printf("exclusion FAIL m=%d x=%.8g t=%.8g\n",m,e[i].x.mid(),e[endT].x.mid());throw std::runtime_error("outer");
        }
    }
    bool excluded(int i,int t)const{
        I diff=K[i]*(U[i+1]-U[t])-2*e[i].A*e[i].S/(m+2);
        return diff.l>0 || ((K[i]-lin).l>0 && (diff+lin*U[t]-loss).l>0);
    }
    // A lower bound for allowed phi(t) at every t of an interval.
    double capacity(int a,int b,int ia=0,int ib=1000000000) const {
        double cap=empty;
        for(int i=max(ia,lowerR);i<min({b,endR,ib});i++){
            if(i<a && excluded(i,a))continue;
            // Derivative bound over every point between t and R.
            I range=e[i].S-e[b].S;
            I small=(K[i]-2*e[b].x*e[i].s/m)/e[b].H - range;
            double bound=small.l;
            if(i+1<a){
                I diff=U[i+1]-U[a];
                I rad=K[i]*diff-e[i].A*(e[i].S-e[b].S);
                if(rad.l>0)bound=max(bound,(rad/(e[i].A-e[b].A)).l);
            }
            double h0=((e[i+1].H+e[b].H)/2).h;
            double p0=e[b].p.l;
            if(i+1<b){
                I ud=U[i+1]-U[b];
                if(ud.l>0){
                    p0=max(p0,(ud*N/(b-i-1)).l);
                    h0=min(h0,((e[i+1].A-e[b].A)/ud).h);
                }
            }
            bound=max(bound,((K[i]-e[i].A*(e[i+1].x+e[b].x)/(m*I(p0)))/h0).l);
            require(bound<=1.e100 && bound>=-1.e100);
            cap=min(cap,bound);
        }
        return cap;
    }
};

#include "tip.h"
int count=0;
double least=10;
I B;
I farzero(I b,I h,I q,I w,I y,int sign){
    I total=0;
    // v from 8 to 32
    for(int j=8;j<32;j++){
        I v(j,j+1),s=pos(v*b),r=inv(v);
        I k=root((1+(1-h)*r)*(1-s)*q)*src(q,s);
        I val(INF,-INF);
        double u=k.l;
        for(int m=1;m<=32;m++){
            double t=m==32?k.h:k.l+(k.h-k.l)*m/32;
            assert(t>=u);val=hull(val,farpair(h,w,y,r,I(u,t)));u=t;
        }
        total=total+val*logb(I(j+1)/j);
    }
    double stop=b.h*32;
    I s(0,stop),r(0,.03125);
    I k=root((1+(1-h)*r)*(1-s)*q)*src(q,s);
    double u=k.l;
    for(int m=1;m<=64;m++){
        double t=m==64?k.h:k.l+(k.h-k.l)*m/64;
        assert(t>=u);assert((sign*farpair(h,w,y,r,I(u,t))).l>0);
        u=t;
    }
    for(double a=stop;a<1;){
        double c=min(a*1.036,1.);
        total=total+farcell(b,h,q,w,y,I(a,c),24)*logb(I(c)/a);
        a=c;
    }
    return total;
}
void verify(I b,I h,int sign,int depth){
    if((b*h).l>.001||(b*(1-h)).l>.02042)return;
    I q=meet(inv(1+b*(1-h)),I(.98,1)),t=meet(pos(b*h),I(0,.001));
    if(q.l>q.h||t.l>t.h)return;
    int n=depth==0?152:depth==1?260:depth==2?420:650;
    int nf=depth==0?8:depth==1?14:depth==2?24:30;
    I w=sq(Wspan(q,t,sign))*q*(1-t),y=root(h*w);
    I ne=vnear(b,h,q,w,y,n,nf);
    I fa=b.l>0?vfar(b,h,q,w,y,nf):farzero(b,h,q,w,y,sign);
    I val=sign*(ne+fa-(1+w)*B);
    if(val.l>0){
        count++;
        least=min(least,val.l);
        return;
    }
    if(depth>10){
        show("b",b);show("h",h);show("w",w);show("ne",ne);show("fa",fa);
        show("signed",val);printf("sign=%d\n",sign);exit(1);
    }
    if(depth>=2&&b.l>0&&b.width()/b.h>.02&&h.width()<.01){
        verify(I(b.l,b.mid()),h,sign,depth+1);
        verify(I(b.mid(),b.h),h,sign,depth+1);
    }else{
        verify(b,I(h.l,h.mid()),sign,depth+1);
        verify(b,I(h.mid(),h.h),sign,depth+1);
    }
}
int main(){
    B=Bspan(I(.98,1),720,16);
    assert(B.h<.449);show("B",B);puts("");
    double a=0;
    while(a<.0215){
        double r=a==0?1.e-6:min(.0215,a*1.18);
        for(int i=0;i<20;i++){
            I h(i/20.,(i+1)/20.);
            for(int sign:{-1,1})verify(I(a,r),h,sign,0);
        }
        printf("b through %.8g count=%d least=%.9g\n",r,count,least);fflush(stdout);
        a=r;
    }
}

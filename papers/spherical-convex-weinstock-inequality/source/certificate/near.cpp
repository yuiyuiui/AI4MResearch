#include "green.h"
using namespace green;
struct Attempt{
    const Setup& t;
    Kernel& K;
    int m;
    int i,j,r0,r1;
    double cap,pmin;
    int calls=0;
    Params used{};
    Report best{};
    Attempt(const Setup& t, Kernel& k,int i,int j,int r0,int r1): t(t),K(k),m(t.m),i(i),j(j),r0(r0),r1(r1){
        cap=t.capacity(i,j,r0,r1);
        pmin=t.e[min(j,r1)].A.l;
        best.worst=-1000;
    }
    bool pass(Params z,int grid){
        if(cap<=0)return false;
        calls++;
        Choice o(t,K,i,j,min(cap,1.13),pmin,z);
        Report out;
        double scale= (z.B==0.?1.:max(.962,1.-2./grid-3.*(j-i)/t.N));
        bool ok=test(o,grid,out,scale);
        if(ok || (out.code==5 && out.worst>best.worst)){best=out;used=z;}
        return ok;
    }
    bool search(int grid,int effort,Params guess={}){
        double x=t.e[i].x.mid();
        if(guess.eta>0&&pass(guess,grid))return true;
        Params h={0,.4,m*.48,.14,.88,.76};
        if(m<=7)h={.70,.40,m*.40,.47,.5,.65};
        else if(m<=9)h={.51,.54,m*.357,.45,.54,.67};
        else if(m<=14)h={.35,.5,m*.356,.38,.64,.70};
        else if(m<=21)h={.12,.45,m*.328,.38,.685,.75};
        else if(m<=26)h={0,.4,m*.397,.15,.87,.76};
        else h={0,.4,m*.47,.125,.92,.8,.93};
        if(x>=.84 && pass(h,grid))return true;
        if(pass({0,.55,m*.83,.14,.9,.7},grid))return true;
        if(pass({0,.5,m*.49,.29,.71,.69},grid))return true;
        if(pass({0,.4,m*1.6,.07,.976,.69},grid))return true;
        if(pass({.34,.4,m*.425,.44,.58,.65},grid))return true;
        if(pass({.56,.38,m*.40,.44,.53,.65},grid))return true;
        if(effort>=1){
            if(pass({.67,.45,m*.4,.475,.5,.65},grid))return true;
            if(pass({.45,.39,m*.41,.47,.5,.66},grid))return true;
            if(pass({0,.4,m*.56,.08,.95,.8},grid))return true;
            if(pass({.23,.5,m*.37,.4,.62,.72},grid))return true;
        }
        if(effort>=2){
            for(double b:{.0,.25,.425,.55,.65,.71}){
                if(m>15&&b>.45)continue;
                for(double v:{.30,.37,.44,.53,.65}){
                    Params p=h;p.B=b;p.eta=v*m;
                    if(pass(p,grid))return true;
                }
            }
        }
        return false;
    }
};

struct GreenCover{
    Setup t;
    Kernel K;
    int m,N,tot=0,calls=0,fails=0;
    Params last{};
    GreenCover(int m,int N,int factor):t(m,N),K(m,factor),m(m),N(N){}
    bool run(int a,int b,int i,int j,int grid,int effort){
        Attempt w(t,K,a,b,i,j);
        if(w.cap==Setup::empty)return true;
        bool ok=w.search(grid,effort,last);
        calls+=w.calls;
        if(ok){
            ++tot;
            last=w.used;
        }
        return ok;
    }
    bool range(int a,int b,int depth){
        int grid=256;
        if(b-a<=N/256)grid=512;
        if(b-a<=N/512)grid=1024;
        if(b-a<=N/1024)grid=2048;
        if(run(a,b,0,b,grid,b-a<=N/256?1:0))return true;
        if(m==6 && b-a<=N/512){
            bool ok=true;
            int jj=b;
            for(int width: {N/25,N/20,N/15,N/12,N/8,N}){
                int ii=max(0,jj-width);
                if(!run(a,b,ii,jj,grid,1)){ok=false;break;}
                jj=ii;
                if(jj==0)break;
            }
            if(ok && jj==0)return true;
        }
        if(b-a<=1||depth<=0){
            if(run(a,b,0,b,2048,2))return true;
            printf("FAIL m=%d a=%d b=%d x=%.8g\n",m,a,b,t.e[a].x.mid());fflush(stdout);
            fails++;
            return false;
        }
        int c=(a+b)/2;
        return range(a,c,depth-1)&&range(c,b,depth-1);
    }
    void go(){
        int end=int(N*(m==6?.99:m==7?1.01:m==8?1.025:m==9?1.04:m<=11?1.055:m<=15?1.085:m<=20?1.1:m<=27?1.11:1.12));
        int span=N/64;
        for(int a=0;a<end;a+=span){
            if(!range(a,min(end,a+span),6))break;
        }
        printf("%s m=%d N=%d end=%d boxes=%d attempts=%d\n",fails?"INCOMPLETE":"OK",m,N,end,tot,calls);fflush(stdout);
    }
};
int main(int argc,char** argv){
    require(argc==5);
    int lo=atoi(argv[1]),hi=atoi(argv[2]),N=atoi(argv[3]),F=atoi(argv[4]);
    require(lo==6 && hi==39 && N==4096 && F==1);
    for(int m=lo;m<=hi;m++){
        GreenCover test(m,N,F);
        test.go();
    }
}

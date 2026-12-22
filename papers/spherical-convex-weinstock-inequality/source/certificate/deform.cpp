#include "warp.h"
#include <array>
using Choice=std::array<double,3>;
bool via_flow(int m,I x){
    if(m<40)return false;
    I X=x.h;
    I B=I(206)/100;
    if(X.h>.8)B=max(B.h,(X+1/X).h);
    I U=I(55)/100;
    if((sq(B)/m-I(18)/100*(1-sq(U)-sq(B)/m)).h>0.)return false;
    I h=I(975)/2000*X, z=rt(1+sq(h))-h;
    I G=I(7)/2+6*X+I(5)/2*pw(X,3);
    return (1+(2*X+I(118)/100*G/(1-sq(X)/m))*z-I(m)/3).h<0.;
}
int flowlimit(const Setup& t){
    if(t.m<40)return t.lowerR;
    int i=t.lowerR;
    while(i<t.endR && via_flow(t.m,t.e[i+1].x))i++;
    return i;
}
struct Work{
    const Setup &t;
    int nt=0,n=0;
    Choice best{.5,.34,.74};
    bool cover(int i,int j,int stride,int depth,int limit,int low){
        int m=t.m;
        double c=t.capacity(i,j,low);
        if(c==Setup::empty)return true;
        double x=t.e[i].x.mid();
        auto pass=[&](Choice a){
            nt++;
            if(warp::test(t,i,j,c,a[0],a[1],a[2],stride)){
                best=a;
                n++;
                return true;
            }
            return false;
        };
        if(pass(best))return true;
        if(x<1.25){
            if(pass({1.,.55,.68}))return true;
            if(pass({1.,.5,.71}))return true;
            if(pass({min(1.,10./m),.46,.73}))return true;
        }
        if(m<16 && pass({1.,x<1.4?.45:x<1.8?.25:.05,x<1.5?.75:.9}))return true;
        if(m>=16 && pass({min(1.,16./m),.38,.75}))return true;
        if(depth>1 || j-i<=8){
            for(double q:{.68,.82,.94,1.0})for(double d:{.38,.25,.1,0.,.52,.6})
                for(double f:{1.,min(1.,9./m)}) if(pass({f,d,q}))return true;
        }
        if(depth>=limit || j-i==1){
            printf("FAIL m=%d i=%d x=%.6g j=%d stride=%d c=%.6g\n",m,i,x,j,stride,c);
            return false;
        }
        int k=(i+j)/2;
        return cover(i,k,max(1,stride/2),depth+1,limit,low)&&cover(k,j,max(1,stride/2),depth+1,limit,low);
    }
};
int main(int argc,char** argv){
    require(argc==7);
    int m0=atoi(argv[1]),m1=atoi(argv[2]),N=atoi(argv[3]),span=atoi(argv[4]),stride=atoi(argv[5]),depth=atoi(argv[6]);
    for(int m=m0;m<=m1;m++){
        require(m0==6 && m1==199 && N==4096 && span==64 && stride==16 && depth==5);
        Setup t(m,N);
        t.outer();
        int low=flowlimit(t),start=low;
        if(m<40)start=int(N*(m==6?.99:m==7?1.01:m==8?1.025:m==9?1.04:m<=11?1.055:m<=15?1.085:m<=20?1.1:m<=27?1.11:1.12));
        Work w{t};
        bool ok=true;
        for(int i=start;low<t.endR && i<t.endT;i+=span){
            int j=min(i+span,t.endT);
            if(!w.cover(i,j,stride,0,depth,low)){ok=false;break;}
        }
        printf("%s m=%d N=%d flow=%d start=%d end=%d tangent=%d boxes=%d attempts=%d\n",ok?"OK":"INCOMPLETE",m,N,low,start,t.endT,t.endR,w.n,w.nt);fflush(stdout);
    }
}

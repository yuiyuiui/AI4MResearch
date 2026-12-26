#include "mid.h"
#include <ctime>
long done=0,tries=0;
double worst=1;
void row(I q,double t0,double t1,int n,int sign,int depth=0){
    assert(t1>t0&&q.h>q.l);
    auto v=panels(q,n);
    double a=t0;
    double w=.025*min(1.,(.03+1-q.h)*4);
    while(a<t1){
        w=min(w,.20*a);
        double b=min(t1,min(a+w,a+.25*(1-a)));
        if(t1-a<1.2*(b-a))b=t1;
        assert(b>a);
        Check c=check(q,I(a,b),sign,v,5);
        tries++;
        if(c.m>1.e-6){
            worst=min(worst,c.m);
            done++;
            w=(b-a)*min(2.,.91*(c.m+c.dt)/max(1.e-10,c.dt));
            a=b;
        }else if(c.w>c.dq*1.12&&w>1.e-8){
            w=(b-a)*max(.22,min(.83,.84*(c.w-c.dq)/c.dt));
        }else if(depth<9){
            double stop=min(t1,a+.17*min(a,1-a)+.0001);
            if(c.w<.002&&n<1000&&c.dq<.003){
                row(q,a,stop,n*2,sign,depth+1);
            }else{
                row(I(q.l,q.mid()),a,stop,n,sign,depth+1);
                row(I(q.mid(),q.h),a,stop,n,sign,depth+1);
            }
            a=stop;
            w=max(w,.04*min(a,1-a));
        }else{
            printf("FAILED n=%d face=%d # %ld ",n,sign,tries);
            show("q",q);show("t",I(a,b));
            printf("m=%.8g fixed=%.8g dt=%.8g dq=%.8g\n",c.m,c.w,c.dt,c.dq);
            exit(1);
        }
    }
}
int main(int argc,char**argv){
    int start=atoi(argv[1]),end=atoi(argv[2]),n=atoi(argv[3]);
    int step=atoi(argv[4]);
    double lo=atof(argv[5]),hi=atof(argv[6]);
    int stop=argc>7?atoi(argv[7]):0;
    for(int j=start;j<end;j+=step){
        I q(j/10000.,min(j+step,end)/10000.);
        assert(q.l>=0&&q.h<=1);
        for(int sign:{-1,1}){
            if(stop!=0&&stop!=sign)continue;
            row(q,lo,hi,n,sign);
        }
        printf("checked %.6f %.6f n=%d min=%.5g ok=%ld tries=%ld CPU=%.2f\n",q.l,q.h,n,worst,done,tries,clock()*1./CLOCKS_PER_SEC);
        fflush(stdout);
    }
}

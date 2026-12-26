#include "mid.h"
#include <ctime>
int main(int argc,char**argv){
    int n=atoi(argv[1]),steps=atoi(argv[2]);
    double prev=1.,goal=atof(argv[3]),lo=atof(argv[4]),hi=atof(argv[5]);
    for(int i=1;i<=steps;i++){
        width_scale=1;
        auto v=panels(1,n);
        width_scale=prev;
        for(auto &p:v)if(p.s.l>=lo&&p.s.h<=hi)p.f=pos(band(1,p.s));
        width_scale=i==steps?goal:1-(1-goal)*i/steps;
        double newscale=width_scale;
        for(int j=0;j<nt;j++) {
            width_scale=prev;
            double l=coeff(nq-1,j,-1),r=coeff(nq-1,j,1);
            assert(l>.491 && r<1.199 && (j>1||l>.801));
            width_scale=newscale;
            assert(l<coeff(nq-1,j,-1) && coeff(nq-1,j,-1)<coeff(nq-1,j,1) && coeff(nq-1,j,1)<r);
        }
        double least=10;
        int tried=0;
        for(int sign:{-1,1}){
            double t=lo,dt=.0001;
            while(t<hi){
                ++tried;
                double next=min(hi,t+min(dt,.1*min(t,1-t)));
                assert(next>t);
                Check c=check(1,I(t,next),sign,v,6);
                if(c.m>1.e-6){
                    least=min(least,c.m);
                    dt=(next-t)*min(2.,.93*c.w/c.dt);
                    t=next;
                }else{
                    if(next-t<1.e-7){
                        printf("failed %d at %.10g m %.6g fixed %.6g face %d\n",i,t,c.m,c.w,sign);
                        exit(1);
                    }
                    dt=(next-t)*max(.2,min(.85,.8*c.w/c.dt));
                }
            }
        }
        printf("step %d %.12g to %.12g n=%d trials=%d least=%.5g CPU=%.3f\n",i,prev,width_scale,n,tried,least,clock()*1./CLOCKS_PER_SEC);fflush(stdout);
        prev=width_scale;
    }
}

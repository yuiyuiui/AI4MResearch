#include "end.h"
int count=0;
double least=10;
void row(I q,bool left,int n,int nf,int depth=0){
    I t=left?I(0,.00002):I(.999998,1);
    for(int sign:{-1,1}){
        auto z=endcheck(left,q,t,sign,n,nf);
        if(z.l<=0){
            if(depth>5){
                show("failure at",q);show("signed",z);printf(" left %d sign %d\n",left,sign);exit(1);
            }
            int m=depth<1?n:n+n/3;
            row(I(q.l,q.mid()),left,m,nf+8,depth+1);
            row(I(q.mid(),q.h),left,m,nf+8,depth+1);
            return;
        }
        least=min(least,z.l);
        ++count;
    }
}
int main(){
    for(bool left:{true,false}){
        int end=left?9800:10000;
        int a=0;
        while(a<end){
            int step=a<6000?72:a<8400?38:20;
            int b=min(end,a+step);
            int n=a<6000?440:a<8400?720:1120;
            int nf=a<6000?24:a<8400?40:56;
            row(I(a/10000.,b/10000.),left,n,nf);
            a=b;
        }
        printf("Left %d through %g least=%.12g count=%d\n",left,end/10000.,least,count);
        fflush(stdout);
    }
}

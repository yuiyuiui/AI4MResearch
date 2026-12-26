#include "unique.h"
#include <ctime>
long passed=0,calls=0; double least=100;
Mesh *sets[3];
void tile(I t,I w,int level,int depth){
    double g=sets[level]->test(t,w);++calls;
    if(g>.00001){
        least=min(least,g);passed++;return;
    }
    if(depth>18){
        show("t",t);show("w",w);printf("failure %.10g\n",g);exit(1);
    }
    if(level<2&&(depth>7||g<-.7)){
        tile(t,w,level+1,depth+1);return;
    }
    if(w.width()>1.7*t.width()/min(t.l,1-t.h)){
        tile(t,I(w.l,w.mid()),level,depth+1);
        tile(t,I(w.mid(),w.h),level,depth+1);
    }else{
        tile(I(t.l,t.mid()),w,level,depth+1);
        tile(I(t.mid(),t.h),w,level,depth+1);
    }
}
void part(double a,double b,int level,double step,int n){
    int k=0;
    while(a<b){
        double z=min(b,a+step*min(a,1-a));assert(z>a);
        I t(a,z),w=height_factor(t);
        double c=w.l;
        for(int i=1;i<=n;i++){
            double d=i==n?w.h:w.l+(w.h-w.l)*i/n;
            assert(d>=c);tile(t,I(c,d),level,0);c=d;
        }
        if(++k%40==0||z==b){
            printf("through %.14g ok=%ld calls=%ld min=%.7g cpu=%.3f\n",z,passed,calls,least,clock()*1./CLOCKS_PER_SEC);
            fflush(stdout);
        }
        a=z;
    }
}
int main(){
    sets[0]=new Mesh(180,4);
    sets[1]=new Mesh(640,10);
    sets[2]=new Mesh(1260,20);
    part(0x1p-38,.0005,0,.12,3);
    part(.0005,.004,1,.040,4);
    part(.004,.025,1,.022,4);
    part(.025,.30,1,.010,8);
    part(.30,.70,1,.008,8);
    part(.70,.997,1,.012,8);
    part(.997,.9998,1,.010,10);
    part(.9998,.99998,1,.04,4);
    part(.99998,1-0x1p-38,0,.1,3);
}

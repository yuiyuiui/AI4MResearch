// Exact final inequalities for five-node phase power. See the corresponding derivation in the paper.
// Compile with -ftrapv. Floating arithmetic only suggests a dual and a center.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using Int=long long;
using Wide=__int128;
using Clock=chrono::steady_clock;
constexpr int N=8192, L=2048, T=5*N, range=4*N, floorGap=921*(N/2048);
constexpr int W=15, localN=N/128, bands=16;
constexpr int ends[bands]={700,940,1080,1180,1240,1290,1335,1380,1425,1470,
                           1530,1610,1730,1870,1970,2048};
static_assert(range==(1<<W));
constexpr Int M=1LL<<36, Q=1LL<<14;
constexpr Wide unit=Wide(2)*M*Q*Q;
double P[]={0.,0.,3.60,2.08};
Int price[]={0,0,360,208};
constexpr int pairsN=10;

struct Pair {int i,j,k;};
struct Edge {Int f,df,u[bands],du[bands];};
struct Table {int start;vector<Edge> data;};
struct Box {
    int l[5],len[5];
    int high(int i)const{return l[i]+len[i];}
};

Pair edge[pairsN];
Table lines[4][W+1][5];
double cosine[T],sine[T];
Int co[T],si[T],ds[T],fx[T],dr[4][2],ck[4][L+1];
Int uph[4][bands][T];
Int alpha,beta,budget,vmax;
Wide budgetQ;
Clock::time_point started;
Int cap,visited=0,fast=0,local=0,checked=0,mixed=0,extra=0;
Int stats[W+1][3];
int smallestLevel=W+1;
double duration_limit;

Wide absv(Wide x){return x<0?-x:x;}
Int narrow(Wide x){
    assert(absv(x)<(Wide(1)<<62));
    return (Int)x;
}
Wide over(Wide n, Wide d){
    assert(d>0);
    if(n<=0)return n/d;
    return (n+d-1)/d;
}
Wide under(Wide n,Wide d){return -over(-n,d);}
double elapsed(){return chrono::duration<double>(Clock::now()-started).count();}
Int readint(){Int x;assert(scanf("%lld",&x)==1);return x;}

void setup(){
    assert(readint()==N && readint()==L && readint()==M);
    for(int k=1;k<=2;k++){
        for(auto &x:dr[k])x=readint();
        for(int j=1;j<=L;j++)ck[k][j]=narrow(over(Wide(1000)*readint(),alpha));
        for(int j=1;j<=L;j++)ck[k][j]=max(ck[k][j],narrow(over(Wide(1000)*readint(),beta)));
    }
    for(int i=0;i<T;i++){
        co[i]=readint();si[i]=readint();ds[i]=readint();fx[i]=readint();
        cosine[i]=co[i]/double(M);sine[i]=si[i]/double(M);
        assert(0<=fx[i] && fx[i]<=8*M && ds[i]>=0 && ds[i]<=M);
    }
    int n=0;
    for(int k=1;k<=2;k++){
        for(int i=0;i<5;i++)edge[n++]={i,(i+k)%5,k};
        int low=k*floorGap,high=T-(5-k)*floorGap;
        const Int d0=ds[k*N];
        for(int i=low;i<=high;i++){
            const Int d=ds[i],v=i-k*N;
            assert(d>M/20);
            Int a=narrow(over(Wide(dr[k][v>=0])*v,N)+d0+1-d);
            Int y=max(abs(d-d0-1),abs(d+1-d0));
            Int b=narrow(over(Wide(y)*y,M));
            int j=1;
            for(int band=0;band<bands;band++){
                Wide top=0;
                for(;j<=ends[band];j++){
                    Int w=4LL*j*L;
                    Int den=Int(L-j)*(L-j)*M+w*d;
                    Wide h=a+over(Wide(b)*w*M,den);
                    top=max(top,h*ck[k][j]);
                }
                uph[k][band][i]=narrow(over(top,M));
            }
        }
        for(int r=0;r<=W;r++){
            int g=1<<r;
            for(int m=1;m<=4;m++){
                Table &table=lines[k][r][m];
                int len=2*range/g+1-m;
                bool found=false;
                for(int j=0;j<len;j++){
                    int l=k*N+j*g-range,w=m*g;
                    if(l+w<low || l>high)continue;
                    if(!found){table.start=j;found=true;}
                    assert(j-table.start==int(table.data.size()));
                    int a=max(l,low),b=min(l+w,high);
                    Edge v;
                    for(int band=-1;band<bands;band++){
                        Int *base=band<0?fx:uph[k][band];
                        Int z0=base[a],z1=base[b];
                        Wide err=0;
                        for(int i=a;i<=b;i++){
                            Wide d=Wide(z0)*(l+w-i)+Wide(z1)*(i-l)-Wide(w)*base[i];
                            err=max(err,band<0?d:-d);
                        }
                        Int adjust=narrow(over(err,w)+over((band<0?2000:750)*M,8LL*N*N));
                        if(band<0){
                            if(max(z0,z1)<=adjust)v.f=v.df=0;
                            else {v.f=z0+z1-2*adjust; v.df=z1-z0;}
                        }else{
                            v.u[band]=z0+z1+2*adjust;
                            v.du[band]=z1-z0;
                        }
                    }
                    table.data.push_back(v);
                }
            }
        }
    }
    assert(n==pairsN);
}

struct Dual {
    double a[5],y[5][2];
};

// Proposal only. Its equation is not relied on.
bool propose(const Box &box,const double *row,double diag,double off,Dual &sol){
    double c[5][5],s[5][5];
    double V[8][9]={};
    for(int i=0;i<5;i++){
        V[i][i]=diag;
        for(int k=1;k<=3;k++){
            int j=(k*(i*N+box.l[i]+box.len[i]/2))%T;
            c[k][i]=cosine[j];s[k][i]=sine[j];
        }
        V[i][5]=V[5][i]=1.;
        V[i][6]=V[6][i]=c[1][i];
        V[i][7]=V[7][i]=s[1][i];
    }
    V[5][8]=5.;
    for(int z=0;z<10;z++){
        auto [i,j,k]=edge[z];
        V[i][j]=V[j][i]=.5*off*row[z];
    }
    for(int k=2;k<=3;k++)for(int i=0;i<5;i++)for(int j=0;j<5;j++)
        V[i][j]+=P[k]/5.*(c[k][i]*c[k][j]+s[k][i]*s[k][j]);
    for(int i=0;i<8;i++){
        int m=i;
        for(int j=i+1;j<8;j++)if(abs(V[j][i])>abs(V[m][i]))m=j;
        if(abs(V[m][i])<1e-9)return false;
        if(m!=i)for(int j=i;j<9;j++)swap(V[m][j],V[i][j]);
        for(int j=i+1;j<8;j++){
            double p=V[j][i]/V[i][i];
            for(int h=i+1;h<9;h++)V[j][h]-=p*V[i][h];
        }
    }
    double x[8];
    for(int i=7;i>=0;i--){
        double p=V[i][8];
        for(int j=i+1;j<8;j++)p-=V[i][j]*x[j];
        x[i]=p/V[i][i];
        if(!isfinite(x[i])||abs(x[i])>1e3)return false;
    }
    auto snap=[](double p){return round(p*16384.)/16384.;};
    sol.a[0]=5.;
    for(int i=1;i<5;i++){
        sol.a[i]=snap(x[i]);
        sol.a[0]-=sol.a[i];
    }
    for(int i=0;i<5;i++)if(!(abs(sol.a[i])<=4.))return false;
    for(int k=1;k<=3;k++){
        double v=x[6],w=x[7];
        if(k>1){
            v=w=0.;
            for(int i=0;i<5;i++){
                v+=c[k][i]*x[i]; w+=s[k][i]*x[i];
            }
            v*=P[k]/5.; w*=P[k]/5.;
        }
        sol.y[k][0]=snap(v);sol.y[k][1]=snap(w);
        if(!(abs(sol.y[k][0])<=64.&&abs(sol.y[k][1])<=64.))return false;
    }
    return true;
}



// Everything below depends on floating values only via validated integers.
struct Cut {
    Wide c,g[5]; // scale unit at center, 6*unit in gradient
};

int support(const Box &box,const Edge *row,const Cut *num,int left,Int lambda,Int ratio=0){
    assert(0<=ratio && ratio<=1000);
    price[2]=360+3240*ratio/1000;
    price[3]=208+208*ratio/1000;
    for(int k=2;k<=3;k++)P[k]=price[k]/100.;
    Int limit=Q*(1000-ratio)/1000;
    // lambda/100 multiplies (1-vmax)*O-vmax*D, where vmax is in thousandths.
    const Int den=100000;
    Int rD=den-lambda*vmax,rO=den+lambda*(1000-vmax);
    if(rD<=0 || rO<=0)return left;
    Int diag=narrow(under(Wide(588)*M*rD,100*den));
    double df[10];
    for(int i=0;i<10;i++)df[i]=row[i].f/(2.*M);
    Dual sol;
    if(!propose(box,df,diag/double(M),rO/double(den),sol))return left;
    Int a[5],y[5][2];
    Int total=0;
    for(int i=0;i<5;i++){
        a[i]=llround(sol.a[i]*Q);
        assert(abs(a[i])<=4*Q);
        total+=a[i];
    }
    assert(total==5*Q);
    Cut q={};
    Wide m[5]={},r[5]={},t[5]={};
    Int curvature=0;
    for(int k=1;k<=3;k++){
        for(int j=0;j<2;j++){
            y[k][j]=llround(sol.y[k][j]*Q);
            assert(abs(y[k][j])<=64*Q);
            curvature+=k*k*abs(y[k][j]);
        }
        if(k>1)q.c-=over(Wide(1000)*M*(y[k][0]*y[k][0]+y[k][1]*y[k][1]),price[k]);
    }
    for(int i=0;i<5;i++){
        auto endpoint=[&](int v){
            Wide w=0;
            for(int k=1;k<=3;k++){
                int j=k*(i*N+v)%T;
                w+=Wide(y[k][0])*(co[j]+(y[k][0]<0));
                w+=Wide(y[k][1])*(si[j]+(y[k][1]<0));
            }
            return narrow(under(2*w,Q));
        };
        Int lo=endpoint(box.l[i]),hi=endpoint(box.high(i));
        Int eps=narrow(over(Wide(16)*M*curvature*box.len[i]*box.len[i],Wide(40)*Q*N*N));
        Int b=lo+hi-2*eps,g=hi-lo;
        q.c+=Wide(2)*diag*(a[i]-Q)*(a[i]-Q)+Wide(b)*a[i]*Q;
        q.g[i]=Wide(6)*g*a[i]*Q;
        m[i]=Wide(4)*diag*(a[i]-Q)+Wide(b)*Q;
        r[i]=Wide(abs(g))*Q;
    }
    for(int z=0;z<10;z++){
        auto [i,j,k]=edge[z];
        Int f=row[z].f,d=row[z].df;
        if(lambda){
            assert((f+d)%2==0 && (f-d)%2==0);
            Int l=narrow(under(Wide(f-d)*rO,2*den));
            Int h=narrow(under(Wide(f+d)*rO,2*den));
            f=l+h;d=h-l;
        }
        int w=box.len[i]+box.len[j];
        assert((6*box.len[i])%w==0);
        int h=6*box.len[i]/w;
        Wide p=Wide(a[i])*a[j];
        q.c+=p*f;
        q.g[i]-=p*d*h;
        q.g[j]+=p*d*(6-h);
        m[i]+=Wide(f)*a[j];m[j]+=Wide(f)*a[i];
        r[i]+=absv(Wide(d)*a[j]);r[j]+=absv(Wide(d)*a[i]);
        t[i]+=abs(f)+abs(d);t[j]+=abs(f)+abs(d);
    }
    Wide ell=4*diag-*max_element(t,t+5);
    if(ell<=0)return left;
    Wide mean=0;
    for(auto v:m)mean+=v;
    mean/=5;
    Wide loss=0;
    for(int i=0;i<5;i++){
        Wide z=absv(m[i]-mean)+r[i];
        if(z>Wide(400)*M*Q)return left;
        loss+=z*z;
    }
    q.c-=over(loss,2*ell);
    if(q.c<=0)return left;
    for(int band=0;band<bands;band++)if(left&(1<<band)){
        const Cut &u=num[band];
        auto bound=[&](Int v){
            assert(v>=0 && v<=limit);
            Wide d=6*(Q*q.c-v*u.c-(Q-v)*budgetQ);
            for(int j=1;j<5;j++)d-=absv(Q*q.g[j]-v*u.g[j]);
            return d>0;
        };
        if(bound(0))return 0;
        if(bound(limit)){left^=1<<band; continue;}
        for(int j=1;j<5;j++)if(u.g[j]){
            Wide v=Q*q.g[j]/u.g[j];
            if(v>0 && v<limit && bound((Int)v)){
                mixed++;left^=1<<band;break;
            }
        }
    }
    return left;
}

bool prove(const Box &box,int level){
    for(int i=0;i<5;i++)if(box.high((i+1)%5)-box.l[i]+N<floorGap){
        fast++;return true;
    }
    {
        bool ok=true;
        for(int i=1;i<5;i++)if(box.high(i)>localN)ok=false;
        if(ok){local++;return true;}
    }
    if(level>=W-2)return false;
    for(int k=1;k<=2;k++){
        Int re=M,im=0,s=0;
        for(int i=1;i<5;i++){
            int j=k*(i*N+box.l[i]+box.len[i]/2)%T;
            re+=co[j]; im+=si[j]; s+=k*((box.len[i]+1)/2);
        }
        Wide lim=12+over(Wide(k==1?200:262)*M,100)+over(Wide(1257)*s*M,1000*N);
        if(Wide(re)*re+Wide(im)*im>lim*lim){fast++;return true;}
    }
    int step=1<<level;
    Edge row[10]; Cut num[bands]={};
    for(int z=0;z<10;z++){
        auto [i,j,k]=edge[z];
        int r=box.len[i]+box.len[j],l=range+box.l[j]-box.high(i);
        int d=k*N+l-range;
        if(d+r<k*floorGap || d>T-(5-k)*floorGap){fast++;return true;}
        assert(r%step==0 && l%step==0 && 1<=r/step && r/step<=4);
        const Table &v=lines[k][level][r/step];
        int u=l/step-v.start;
        assert(0<=u && u<int(v.data.size()));
        row[z]=v.data[u];
        assert(6*box.len[i]%r==0);
        int g=6*box.len[i]/r;
        for(int b=0;b<bands;b++){
            num[b].c+=Wide(row[z].u[b])*Q*Q;
            num[b].g[i]-=Wide(g)*row[z].du[b]*Q*Q;
            num[b].g[j]+=Wide(6-g)*row[z].du[b]*Q*Q;
        }
    }
    checked++;
    int left=support(box,row,num,(1<<bands)-1,0);
    if(left){
        for(Int ratio:{1000,30,80,160,300,500,700}){
            left=support(box,row,num,left,0,ratio);
            if(!left)break;
        }
    }
    if(left && vmax<1000){
        extra++;
        for(Int lambda: {20,40,60,80,100,120,140,160,180}){
            left=support(box,row,num,left,lambda);
            if(!left)break;
        }
    }
    if(!left){
        smallestLevel=min(smallestLevel,level);
        stats[level][2]++;
        return true;
    }
    return false;
}

bool visit(Box &b){
    if(++visited>cap)return false;
    if(visited%200000==0){
        double when=elapsed();
        if(when>duration_limit)return false;
        if(visited%5000000==0)fprintf(stderr,"visits %lld elapsed %.2f\n",visited,when);
    }
    int p=W,j=1;
    for(int i=1;i<5;i++){
        if(b.len[i]>b.len[j])j=i;
        p=min(p,__builtin_ctz(unsigned(b.len[i])));
    }
    stats[p][0]++;
    if(prove(b,p)){
        stats[p][1]++;
        return true;
    }
    if(b.len[j]==1){
        printf("unresolved");
        for(int i=0;i<5;i++)printf(" %d",b.l[i]);
        printf("\n");return false;
    }
    b.len[j]/=2;
    if(!visit(b))return false;
    b.l[j]+=b.len[j];
    if(!visit(b))return false;
    b.l[j]-=b.len[j];
    b.len[j]*=2;
    return true;
}


int main(int argc,char**argv){
    if(argc<5){
        printf("Usage: program 1000alpha 1000beta 5000Emax 1000vmax [nodecap] [timecap]\n");
        return 1;
    }
    started=Clock::now();
    alpha=atoll(argv[1]); beta=atoll(argv[2]); budget=atoll(argv[3]); vmax=atoll(argv[4]);
    assert(26<=alpha && alpha<=100 && 21<=beta && beta<=100);
    assert(0<budget && budget<=4000 && 0<vmax && vmax<=1000);
    budgetQ=over(budget*unit,1000);
    cap=argc>5?atoll(argv[5]):3000000;
    duration_limit=argc>6?atof(argv[6]):30.;
    setup();
    printf("mesh %d gap %d local %d alpha %lld beta %lld 5E %lld v %lld in thousandths setup %.3f s\n",N,floorGap,localN,alpha,beta,budget,vmax,elapsed());fflush(stdout);
    Box b={};
    for(int i=1;i<5;i++)b.len[i]=range;
    bool ok=visit(b);
    for(int i=W;i>=0;i--)if(stats[i][0])
        printf("level %d visits %lld done %lld dual %lld\n",i,stats[i][0],stats[i][1],stats[i][2]);
    printf("visited %lld fast %lld local %lld dual checks %lld mixed %lld extra %lld minlevel %d elapsed %.3f\n",visited,fast,local,checked,mixed,extra,smallestLevel,elapsed());
    if(ok)printf("PASS\n");else printf("INCOMPLETE\n");
    return ok?0:1;
}


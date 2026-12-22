// Closed boxes for four source fractions. Include interval arithmetic only.
#include "five6_interval.hpp"
#include <map>
using Arr=array<I,5>;
const I DD=decimal(1339),DD2=sq(DD),Z=decimal(11595,10000),F=root(Z);
const I ht=I(1)/5,H=sq(ht)*root(ht),h45=H/25,rt2=root(2);
const I dm=decimal(1039,10000),am=decimal(104),v=decimal(35123,1000000),pb=decimal(5593,1000000),ab0=decimal(97424,1000000);
const I gap=decimal(15923,1000000),phi=decimal(18748,1000000);
constexpr int DS=128,DL=64, DK=200;
struct Bound {I slope;Arr coeff;};
vector<Bound> rows;
struct Rsl{
    I lower,upper,mid,c,z,lambda;
    double val(I K){
        double a=clamp(((DD2+Z-sq(K*mid))/(2*z)).mid(),0.,lambda.a);
        I first=(lambda-a)*DD2-decimal(1159)*a+sq(a)*z,sec=sq(K)*a;
        return max((first/lower+sec*lower).b,(first/upper+sec*upper).b);
    }
    Rsl(I l,I r,I cc,double factor):lower(l),upper(r),mid((l+r)/2),c(cc){
        I u=min(.93,mid.mid()*factor);
        lambda=(1+sq(u))/(2*u);
        I z0=min(1.,((decimal(291,10000)+decimal(413)*r*cc/decimal(345)+1.5*sq(r*cc))/(1-sq(r*cc))).b);
        I psi=(u+z0)/(1+u*z0);
        I w=u*(u*psi+cc*r)/(1+u*psi*cc*r);
        assert(w.b<1);
        z=2*u/(1-sq(u))*(Z+2*w*(decimal(383)+w*(decimal(134)+w*(decimal(74)+w*decimal(38)/(1-w)))));
    }
};
struct Table{
    vector<I> level;
    Table(int i,int l):level(rows.size(),I(-1,-1)){
        I s0=I(i)/DS,s1=I(i+1)/DS,D=I(l)/DL,c=decimal(345)*root(D);
        vector<Rsl> opt;
        for(double t:{.10,.16,.22,.28,.34,.40,.46,.52,.58,.64,.70,.76,.82,.88,.94,1.,1.10,1.20,1.40,1.60})opt.emplace_back(s0,s1,c,t);
        I A=DD2/s0;
        for(int i=0;i<362;i++){
            I K=I(i+1)/DK,lo=I(i)/DK;
            I base=(DD+F)*K;
            double r=min(A.b,(base+decimal(383)*c).b);
            for(auto &p:opt)r=min(r,p.val(K));
            assert(r>=0);
            I X=min(A.b,(base+Z*c).b),Y=min((DD/s0).b,(K+F*c).b);
            I a=decimal(149)*c+(H*(decimal(1008)*r+decimal(89)*X)+rt2*decimal(4230)*h45*Y)/am;
            I p=decimal(24)*c+H*(decimal(1180)*r+decimal(264)*X)+rt2*(decimal(12550)+decimal(156)*decimal(4230))*h45*Y;
            I m=p*pb/dm+v*a*ab0+decimal(15,10000)/s0;
            I cost=sq(p)/dm+v*sq(a)+sq(m)/gap;
            I lin=2*m*phi/gap;
            cost.verify();lin.verify();
            for(size_t j=0;j<rows.size();j++){
                I rest=cost-rows[j].slope*sq(lo);
                level[j].a=max(level[j].a,rest.b);
                level[j].b=max(level[j].b,(rest+lin).b);
            }
        }
        for(auto &b:level)b.verify();
    }
};
map<pair<int,int>,Table> cache;
long long calls=0,geom=0,dip=0,passed=0,bad=0;
double worst=-100;
int mxdepth=0;
I positive(I x){return I(max(0.,x.a),max(0.,x.b));}
I upper(I x){return x.b;}
void cover(int sbin,I x,I y,I d,int num=0){
    calls++;
    mxdepth=max(mxdepth,num);
    I s=I(sbin,sbin+1)/DS;
    I o=1-x-y-d;
    if(o.b<0)return;
    o=positive(o);
    x.b=min(x.b,(I(1)-y.a-d.a).b);
    y.b=min(y.b,(1-I(x.a)-d.a).b);
    d.b=min(d.b,(1-I(x.a)-y.a).b);
    if(x.b<x.a||y.b<y.a||d.b<d.a)return;
    I m2=s*root(x/I(decimal(3619413,100000).a,decimal(3619415,100000).b));
    I m3=s*root(y/I(decimal(420590,100000).a,decimal(420591,100000).b));
    if(m2.a>decimal(291,10000).b||m3.a>decimal(338).b||(sq(s)*(x+y)).a>decimal(517).b)return;
    m2.b=min(m2.b,decimal(291,10000).b);m3.b=min(m3.b,decimal(338).b);
    I g=(m3+root(sq(m3)+4*sq(m2)))/2;
    I L=root(positive(1-(3+m2)*5*sq(s)*o/(2*decimal(1777))));
    I t=root(x/decimal(3619413,100000)),u=root(y/decimal(42059,10000));
    I Qd=decimal(588339,100000);
    I cap=(4*sq(t)+2*sq(u)+4*t*u)*Qd/5+Qd*o/decimal(1777)*((3+m2)*(1+g)/(1+L)-1);
    if(d.a>cap.b){geom++;return;}
    d.b=min(d.b,cap.b);
    o.a=max(o.a,(1-I(x.b)-y.b-d.b).a);
    I m4sq=(5*sq(s)*(o/decimal(1777)+d/decimal(588336,100000))-6*sq(m2)-4*sq(m3))/2;
    if(m4sq.b<0){geom++;return;}
    I m4=root(positive(m4sq));
    I m7=m2+root(positive(2*(1-L)));
    I p7=2*m7/7+2*m2/5+(m3*m4+sq(m2)*m3)/3;
    I p5=2*L/5-2*m2*m3/3;
    I delta=decimal(5710)*sq(positive(p5-decimal(803)*2*m3/3-decimal(332)*p7));
    if((decimal(227,10000)*3125*m2+delta).a>decimal(2060).b){dip++;return;}
    I phase0=1,phase1=1,e=5*sq(s);
    I fac=1-decimal(9,10)*x-y/2;
    auto update=[&](int a,int b,int c,int f){
        phase0=min(phase0.b,min(decimal(a).b,(decimal(c)*fac).b));
        phase1=min(phase1.b,min(decimal(b).b,(decimal(f)*fac).b));
    };
    update(52,33,53,34);
    if(e.b<=3)update(44,29,46,30);
    if(e.b<=2)update(34,25,37,27);
    if(e.b<=1.25)update(30,23,32,24);
    if(e.b<=.75)update(27,22,29,23);
    if(e.b<=decimal(4,10).a)update(26,21,27,22);
    if(o.b<=d.a)update(40,29,43,30);
    if((3*o).b<=(2*d).a)update(34,25,37,27);
    if((7*o).b<=(3*d).a)update(31,23,33,25);
    I a=phase0/decimal(52),b=phase1/decimal(33);
    I jj=min(1.,max(a.b,b.b)),j=root(jj);
    I fee=decimal(839,100000)*a+decimal(4722,100000)*b+decimal(603,100000)*decimal(1270)*j+sq(phi)*jj/gap;
    int lev=min(DL,(int)ceil(d.b*DL));
    assert(lev>=0);
    auto &table=cache.try_emplace(pair(sbin,lev),sbin,lev).first->second;
    double best=10.;
    for(size_t p=0;p<rows.size();p++){
        auto &v=rows[p].coeff;
        I cg=table.level[p];
        I proj=cg.a+(I(cg.b)-cg.a)*j;
        I lhs=fee+proj+v[0]*jj+v[4]+(v[1]-v[4])*x+(v[2]-v[4])*y+(v[3]-v[4])*d;
        lhs.verify();
        best=min(best,lhs.b);
    }
    if(best<-.0001){passed++;worst=max(worst,best);return;}
    double X=(x.b-x.a)*2,Y=y.b-y.a,D=d.b-d.a;
    if(num>=32||max({X,Y,D})<.0003){
        if(++bad<=10)fprintf(stderr,"residual loss %.7f at s %.6f x %.6f y %.6f d %.6f o %.6f j %.5f\n",best,s.mid(),x.mid(),y.mid(),d.mid(),o.mid(),j.mid());
        if(bad>10000)exit(1);
        return;
    }
    if(X>=Y&&X>=D){cover(sbin,{x.a,x.mid()},y,d,num+1);cover(sbin,{x.mid(),x.b},y,d,num+1);}
    else if(Y>=D){cover(sbin,x,{y.a,y.mid()},d,num+1);cover(sbin,x,{y.mid(),y.b},d,num+1);}
    else{cover(sbin,x,y,{d.a,d.mid()},num+1);cover(sbin,x,y,{d.mid(),d.b},num+1);}
}
int main(int argc,char**argv){
    assert(argc==2&&numeric_limits<double>::is_iec559&&fegetround()==FE_TONEAREST);
    ifstream in(argv[1]);int a;
    while(in>>a){
        Bound r;r.slope=decimal(a,10000000);
        for(I& v:r.coeff){int b;assert(in>>b);v=decimal(b,1000000);}
        rows.push_back(r);
    }
    assert(rows.size()==5);
    for(int s=32;s<=113;s++){
        cover(s,I(0,decimal(210).b),I(0,1),I(0,1));
        if(s%10==0)fprintf(stderr,"sbin %d count %lld residual %lld\n",s,calls,bad);
    }
    printf("calls %lld geometric %lld dipole %lld signed %lld failures %lld depth %d loss %.10f tables %zu\n",calls,geom,dip,passed,bad,mxdepth,worst,cache.size());
    assert(bad==0 && passed>0 && worst<-.0001);
}


"""Five-sided estimates from the preliminary stage, with a projected variance bound."""
import pentspec_cover as p
from pentspec_cover import R,dk,modes,printrow,reg,qref,rho,H,H2,D,M,one,zero
A,B=reg.A,reg.B
def variance():
    # Only the common preliminary bounds enter this compression.
    Y=R('1.876')
    Gl=R('.1036')
    top=R('5.205')
    assert p.params(Y)[2]<top and A-qref*(A+top*H2)>Gl
    assert qref/Gl<R('3.821')
    ac=(1-p.eta*R('.447')**2*Y*H2/((p.eta-1)*A*Gl))/(B+Y*H2)
    assert ac>R('14.1')
    assert rho>R('.393') and qref<R('.396') and A<R('.173') and 1/B<R('14.69')
    assert R('.928')**2<12*R('.072')
    c2,c3=R('.082'),R('1.74')
    assert 3125*dk(2)[0]*R('.04347')**2<c2
    assert 3125*dk(3)[0]*4/9*R('.821')/R('4.2059')<c3
    for k in range(2,128):
        f=min(k-2,2)
        assert dk(k)[1]/dk(k)[0]>[R('.722'),R('.796'),R('.845')][f]
        assert modes(k)[0]/dk(k)[0]<[R('.00262'),R('.00093'),R('.00039')][f]
    assert R(2)/128**2<R('.00039') and dk(1)[1]>R('.0227')
    err=(R('.00039')*Y+R('.00054')*c3+R('.00223')*c2).sqrt()+R('.135').sqrt()*H*Y
    # val bounds (M-A)/H^2. xsq includes the squared ground projection.
    val=xsq=zero
    for j in range(188):
        l,r=R(j)/100,R(j+1)/100
        low=max((R('.572')+rho*l).lower(),(R('.845')*l-R('.123')*c2-R('.049')*c3).lower())
        c=R('1.002')+R('.396')*r+R('14.69')*(1+p.eta*A/Gl)*H2*Y*Y-low
        v=R('14.1')/R('1.30')
        k0=R('3.821')
        b=v-k0
        x=(v*err+(v*k0*err**2+b*c).sqrt())/b
        assert x>err
        val=max(val,(r+x*x/Gl).upper())
        xsq=max(xsq,(x*x+Y**2*H2).upper())
    p2=(H2*(R('1.002')+R('.396')*val+2*H2*Y**2/Gl)/R('.0227')).upper()
    printrow('variance',ac,err,val,p2,xsq)
    return val,p2,xsq
def params(y,m0,xsq,e):
    G=(A-qref*(A+H2*m0)).lower()
    K=(qref/G).upper()
    assert G>0 and 0<K<60 and e>1
    p.kap0=(K*60/(60-K)).upper()
    p.kap=(K*120/(120-K)).upper()
    p.a=((1-e/(e-1)*xsq*H2/(A*G))/(B+y*H2)).lower()
    g1=(R('14.69')-p.a+R('1.30')*p.kap0).upper()
    # The order zero and two tests have common pairing modulus, profile r^2 U.
    b=p.a-R('1.072')*p.kap
    d=dk(2)[0]/A+4*dk(1)[0]
    f=d+4*dk(1)[0]
    C=d*f/(d+f)
    delta2=(1-dk(3)[0]/dk(2)[0])*(1-dk(4)[1]/dk(3)[1])
    L=R('14.69')*e*A/G
    assert b>L*C and C>0 and delta2>0 and d>0 and f>0 and L>0
    gp=(L*b*delta2/(b-L*C)).upper()
    assert p.a>R('1.30')*p.kap0 and p.kap0>p.kap and min(g1,gp)>0
    def charge(i):
        return (g1*i*i+gp*y*i+R('5.4')*y*y+R('5.795')*y).upper()
    return charge,g1,gp
def step(y,W,rad,top,low,base,m0,xsq,e):
    for _ in range(4):
        charge,g1,gp=params(y,m0,xsq,e)
        c=p.minrate(W,rad)
        assert p.a>R('12.1') and c>0
        i=y
        for j in range(3):
            raw=(rho*y+top+H2*charge(i)-c*base).upper()
            i=raw if j==2 else min(y,raw)
            assert i>0
        cost=charge(i)*H2
        # Only the source comparison uses c_eff. The direct estimate uses c.
        m=(top-low+cost-c*base).upper()
        c_eff=(c*(1+H2*(g1*i+gp*y))).lower()
        assert p.direct(c)>0
        yn=((top+cost)/p.direct(c)).upper()
        assert yn>0
        y=min(y,yn)
    return y,c_eff,m
if __name__=='__main__':
    m,a,x=variance()
    for e in ['1.10','1.15','1.2','1.25','1.32']:
        _,g1,gp=params(R('1.876'),m,x,R(e))
        printrow('a,g1,gp',p.a,g1,gp)

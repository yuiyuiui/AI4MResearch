"""Closed triangle interval tests on the new comparison of disk and regular modes."""
from flint import arb as R,ctx,arb_poly as Poly
from math import comb,factorial as fac
from balance_phase import dk,moment
from shared_phase import dual
from eighth_data import values
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
rt=R(2).sqrt()
q=R('.3945')
def harmonics(n,L,cut):
    c=(Poly([1,-1])**4*Poly([1,-R('.34')])**2).coeffs()
    def w(k):return sum(d*dk(k+i)[0] for i,d in enumerate(c))
    raw=[]
    for k in range(2,n-1):
        a=moment(0,n,k)
        assert a>0
        p=(w(k)-k*k*((n-k)*(w(n-1)/(n-1)**2-w(n+1)/(n+1)**2)+w(2*n-k)/(2*n-k)**2))/a
        raw.append([moment(1,n,k)/a-q,2*dual(k)/a,p])
    s=4*n**3*sum(w(n*l+1)/l**2 for l in range(1,21))+720/(R(n)**4*8*20**8)
    iv=2*rt*L.sqrt()/n*(sum((n**3*w(n*l+1)).sqrt()/(l*(l-R(cut)/n)) for l in range(1,21))+2*R(180).sqrt()/n**2*2/(9*R(20)**R('4.5')))
    p0=Poly([1,-1])**4*Poly([1,-R('.34')])**2
    l=8
    b=R('.09')
    y=Poly([0,1])
    Q=(y+b*Poly([1,-1])**l)*p0
    for i in range(512):
        t=R(i).union(R(i+1))/512
        u=t+b*(1-t)**l
        der=(1-l*b*(1-t)**(l-1))*(1-t)*(1-R('.34')*t)-u*(4*(1-R('.34')*t)+R('.68')*(1-t))
        assert der<0
    def charge(k):
        def z(k):return sum(d*dk(k+i)[0] for i,d in enumerate(Q.coeffs()))
        return (z(k)-k*k*((n-k)*(z(n-1)/(n-1)**2-z(n+1)/(n+1)**2)+z(2*n-k)/(2*n-k)**2))/moment(0,n,k)
    m=[raw[i][0] for i in [0,1,4]]
    assert m[2]>m[1]>m[0]>0
    d=[max([R(0)]+[x[1].upper() for x in raw[i:j]]) for i,j in [(0,1),(1,min(4,cut-1)),(4,cut-1)]]
    p=[w(3)/moment(0,n,2),max((w(k+1)/moment(0,n,k)).upper() for k in range(3,6)),charge(6),charge(6)]
    return m,d,p,s,iv
def scalar(n,mesh=96,cut=6,alpha='.20'):
    assert (n,cut) == (8,5)
    var=values(n)
    A,J,L,d2,d5,C,E,D,ep,W,beta,fr,gr,H,rf,rg,U,V,du,dv,W0,W1,fu,gv,ang,flx,car,x1,x2,x3,y0,y1,y2,y3=var.values()
    h=R(1)/n
    H0=h**R('2.5')
    assert 1/R('5.78319')-q*(1/R('5.78318')+12*h**5)>R('.1045')
    mf=6
    mg=R('14.69')
    a=8*h
    v=2*(a/2).exp()*sum(comb(4,l)*R(2)**(l-4)*fac(l)/(7-a-l)**(l+1) for l in range(5))+2*(-R(4)).exp()*R(13)/32/(1-(-R(1)).exp())**(2+a)
    v=R(".335")**2
    def b0(k):return R(fac(k))/4**(k+1)
    b1=(b0(8)+(2+a)*b0(7)+(1+2*a)*b0(6)+a*b0(5)).sqrt()
    assert 24*(R(4).zeta()-R(5).zeta())<R('1.05')**2
    Bf=fr+mf*H
    Bg=gr+mg*H
    F=1+Bg*h**3
    assert Bf<Bg
    j0=y0+(1+y0*y0).sqrt()
    K=(j0*j0+x1+2*y1*j0).sqrt()
    mbar=1+x1+2*y1*j0+8*h*(2*J).sqrt()*j0*v.sqrt()
    mf0=(1+fr*h**3)**2*mbar+(2+2*fr*h**3+6*H*h**3)*6*H*h**3*K**2+rt*J.sqrt()*j0*h**2*(2+2*fr*h**3+6*H*h**3)*6*W0
    ef=L*(mf*du*h)**2
    dm=mf0+R('.174')*ef
    assert R('.1045')-dm*E*h**5>R('.104') and ef*E*h**5<R('.001')
    z=(R('1.001')*(12+dm*E)/R('.104')).sqrt()*H0
    g0=(rf**2+L*(mf*du)**2*E).sqrt()
    g1=(rg**2+L*(mg*dv)**2*E).sqrt()
    assert R('.0682')+R('.174')*g0*g0*h**7<R('.263')**2
    assert 1+(mg-R('5.78'))*R('.263')**2<R('1.30')**2
    assert (R('.069')+(12+dm*E)*h**5).sqrt()+1/R(40).sqrt()<R('.43')
    assert 4*n**5*moment(0,n,2)/4>439
    c=((1+(E/439).sqrt()+(E/A).sqrt())/(2*A)).sqrt()
    cg=c
    li=mf*U
    lj=mg*V
    Z=2*D*K+c*D**2
    Y=K+c*D
    t=F*F*H0*Z+F*(li+lj)*(2*h**R('4.5')*Y+R('6.5').sqrt()*c*h**R('3.5'))
    s=F*H0*Z+2*li*h**R('4.5')*Y
    aa=c*R('6.5').sqrt()*li*h**R('3.5')/R('.068')+s/R('.104')
    ab=R('.43')*D*H0/R('.104')
    pa=R('.607')*t+R('.069')*(1-R('.393')**2)*aa
    pb=R('.069')*(1-R('.393')**2)*ab+R('.069')*(2*g1+R('1.60')*g0+q*R('1.30')*g0)*h**R('3.5')
    cross=R('.295')+(g0+R('1.30')*g1)*h**R('3.5')
    from adjoint_mass import env
    vals,_=env(n,R('.1955'),True)
    t0=32
    top=(1+vals[-1].sqrt()).upper()
    for i in range(t0,len(vals)-1):
        top=max(top,((1-R('.393')*(-2*h*(i+1)/128).exp())*(1+vals[i].sqrt())).upper())
    e=R(t0)/128
    loss=top*D*H0+h*h*W*e**(2-beta)*(1-R('.393')*(-2*h*e).exp())/(2-beta)
    cst=R('.024')
    gap=R('.393')*(R('.1729')*(1-q*q)-R('.85')*(R(1)/26+R('.174')*g0**2*h**7)-loss)-pb**2/R('.104')-cst*ab**2-2*q*q*R('.174')*cross*z
    pc=pa**2/R('.104')+cst*aa**2
    mix=pa*pb/R('.104')+cst*aa*ab+q*q*dm*cross*H0*E.sqrt()
    print('projection',n,*[x.str(6) for x in [j0,K,mbar,mf0,dm,z,loss,aa,ab,pa,pb,gap,pc,mix]],flush=True)
    assert gap>R('.03585')
    T=rt*h*(8*R('2.64')*b1+4*(fr+gr)*R('1.05'))
    fee=J.sqrt()*h*(flx+2*h*h*(T+car) if n==10 else flx+h*h*car)
    ang0=J.sqrt()*h**3*((2*gr+mg*H)*mg*W1+q*(2*fr+6*H)*6*W0)
    rad=R('2.67')
    c3=R('.069')*L*(mg*dv*h)**2
    m,d,p,s,iv=harmonics(n,L,cut)
    al=R(alpha)
    high=p[2].upper() if cut<6 else max((al*p[2]).upper(),p[3].upper())
    low=[d[i]+2*(al*p[i] if i<2 else high)/(cut+1)**2 for i in range(3)]
    j2=2*L*s/(cut+1)**2+(1/al-1)*(cut*iv/(cut+1))**2
    def bound(x,y,z):
        j=min(R(1),(R('.2')*x+R('.50')*y+z).sqrt().upper(),((d2*x+d5*y).sqrt()+z.sqrt()).upper())
        r=y0*j
        ga=r+(1+r*r).sqrt()
        mean=1+x1+2*y1*j*ga+8*h*(2*J).sqrt()*j*ga*v.sqrt()
        cost0=(rad*h**3+8*h**5)*mean - h**3*(rad-R('.207'))
        cost1=h**3*(x2+2*y2*j*ga)
        adj=min((R('.210')*j*ga).upper(),(R('.328')+(R('.0185')*j*j-R('.32')-R('.0045')*(x-1/R(mesh))-R('.079')*(y-1/R(mesh)))/R('1.312')+R('.00445')*j*ga).upper())
        cost2=rt*h*h*(ang0*ga*j+2*R('.847')*mg*adj)
        vol=rt*R('.263')*(h**3*(x3+2*y3*j*ga).sqrt())
        ell=(low[0]*x+low[1]*y+low[2]*z+j2*j*j+(iv*j)**2+2*iv*j*(d[0]*x+d[1]*y).sqrt()).sqrt()+vol+fee*j
        mass=C*(m[2]-(m[2]-m[0])*x-(m[2]-m[1])*y)
        c=cg*z.sqrt()
        K=(ga*ga+x1+2*y1*j*ga).sqrt()
        Z=2*D*K+c*D**2
        Y=K+c*D
        t=F*F*H0*Z+F*(li+lj)*(2*h**R('4.5')*Y+R('6.5').sqrt()*c*h**R('3.5'))
        s=F*H0*Z+2*li*h**R('4.5')*Y
        a0=c*R('6.5').sqrt()*li*h**R('3.5')/R('.068')+s/R('.104')
        p0=R('.607')*t+R('.069')*(1-R('.393')**2)*a0
        pc=p0**2/R('.104')+cst*a0**2
        mix=p0*pb/R('.104')+cst*a0*ab+q*q*dm*cross*H0*E.sqrt()
        margin=mass-cost0-cost1-cost2-c3*j*j-pc-(q*ell+mix)**2/gap
        return margin,j,mass,cost0,cost1,cost2,c3*j*j,vol,fee,iv,ell
    best=R(1)
    for i in range(mesh):
        for k in range(mesh-i):
            val=bound(R(i+1)/mesh,R(k+1)/mesh,R(mesh-i-k)/mesh)
            if val[0].lower()<best:
                best=val[0].lower();point=i,k;record=val
    print('margin',n,point,*[v.str(6) for v in record],flush=True)
    return best
if __name__=='__main__':assert scalar(8,256,5,".35")>R('.00979')


"""Closed triangle interval tests on the new comparison of disk and regular modes."""
from flint import arb as R,ctx,arb_poly as Poly
from math import comb,factorial as fac
from balance_phase import dk,moment
from shared_phase import dual
from seventh_data import values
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
    m=[raw[i][0] for i in [0,1,3]]
    assert m[2]>m[1]>m[0]>0
    d=[max([R(0)]+[x[1].upper() for x in raw[i:j]]) for i,j in [(0,1),(1,min(4,cut-1)),(4,cut-1)]]
    p=[w(3)/moment(0,n,2),max((w(k+1)/moment(0,n,k)).upper() for k in range(3,6)),charge(5),charge(5)]
    def ip(k):return 2*rt*L.sqrt()/n*(sum((n**3*w(n*l+1)).sqrt()/(l*(l-R(k)/n)) for l in range(1,21))+2*R(180).sqrt()/n**2*2/(9*R(20)**R('4.5')))
    i2=ip(2)
    return m,d,p,s,iv,i2
def scalar(n,mesh=96,cut=6,alpha=None):
    assert (n,cut) == (7,5)
    var=values(n)
    A,J,L,d2,d5,C,E,D,ep,W,beta,fr,gr,H,rf,rg,U,V,du,dv,W0,W1,fu,gv,ang,flx,car,x1,x2,x3,y0,y1,y2,y3=var.values()
    h=R(1)/n
    H0=h**R('2.5')
    assert 1/R('5.78319')-q*(1/R('5.78318')+12*h**5)>R('.1044')
    mf=6
    mg=R('14.69')
    v=R(".346")**2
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
    assert R('.1044')-dm*E*h**5>R('.104') and ef*E*h**5<R('.001')
    z=(R('1.001')*(12+dm*E)/R('.104')).sqrt()*H0
    g0=(rf**2+L*(mf*du)**2*E).sqrt()
    g1=(rg**2+L*(mg*dv)**2*E).sqrt()
    assert R('.0682')+R('.174')*g0*g0*h**7<R('.263')**2
    assert 1+(mg-R('5.78'))*R('.263')**2<R('1.30')**2
    assert (R('.069')+(12+dm*E)*h**5).sqrt()+1/R(40).sqrt()<R('.43')
    assert 4*n**5*moment(0,n,2)/4>221
    c=((1+(E/221).sqrt()+(E/A).sqrt())/(2*A)).sqrt()
    cg=c
    li=mf*U
    lj=mg*V
    ab=R('.43')*D*H0/R('.104')
    pb=R('.553')*R('.43')*D*H0
    cross=R('.295')+(g0+R('1.30')*g1)*h**R('3.5')
    from adjoint_mass import env
    vals,_=env(n,R('.2305'),True)
    t0=32
    top=(1+vals[-1].sqrt()).upper()
    for i in range(t0,len(vals)-1):
        top=max(top,((1-R('.393')*(-2*h*(i+1)/128).exp())*(1+vals[i].sqrt())).upper())
    e=R(t0)/128
    loss=top*D*H0+h*h*W*e**(2-beta)*(1-R('.393')*(-2*h*e).exp())/(2-beta)
    cst=R('.024')
    gap=R('.393')*(R('.1729')*(1-q*q)-R('.85')*(R(1)/26+R('.174')*g0**2*h**7)-loss)-pb**2/R('.104')-cst*ab**2-2*q*q*R('.174')*cross*z
    print('projection',n,*[x.str(7) for x in [j0,K,mbar,mf0,dm,z,loss,ab,pb,gap]],flush=True)
    assert gap>R('.0315')
    fee=J.sqrt()*h*(flx+h*h*car)
    ang0=J.sqrt()*h**3*((2*gr+mg*H)*mg*W1+q*(2*fr+6*H)*6*W0)
    rad=R('2.989')
    c3=R('.069')*L*(mg*dv*h)**2
    m,d,p,s,iv,i2=harmonics(n,L,cut)
    print('harmonics', *[[float(b) for b in ar] for ar in [m,d,p]], float(s),float(iv))
    high=p[2].upper()
    low=[d[0],d[1],2*high/36]
    j2=2*L*s/36+iv*iv
    c2=(d[0]*(1-2*R(4)/36)+8*p[0]/36**2).sqrt()
    c5=(d[1]*(1-2*R(9)/36)+50*p[1]/36**2).sqrt()
    print('innov',float(c2),float(c5),float(i2))
    def bound(x,y,z):
        j=min(R(1),(R('.1')*x+R('.40')*y+z).sqrt().upper(),((d2*x+d5*y).sqrt()+z.sqrt()).upper())
        r=y0*j
        ga=r+(1+r*r).sqrt()
        mean=1+x1+2*y1*j*ga+8*h*(2*J).sqrt()*j*ga*v.sqrt()
        cost0=(rad*h**3+8*h**5)*mean - h**3*(rad-R('.275'))
        cost1=R(0)
        adj=R('.00583')*j*ga+R('.01285')*j*j+R('.1045')
        cost2=rt*h*h*(ang0*ga*j+2*R('.847')*mg*adj)
        vol=rt*h**4*(x3+2*y3*j*ga).sqrt()
        ell=(low[0]*x+low[1]*y+low[2]*z+j2*j*j+2*j*(i2*c2*x.sqrt()+iv*c5*y.sqrt())).sqrt()+vol+fee*j
        mass=R('.335')-R('.064')*x-R('.021')*y
        c=cg*z.sqrt()
        K=(ga*ga+x1+2*y1*j*ga).sqrt()
        Z=K*(R('1.167')+D)+c*R('1.36')
        Y=K+c*R('1.167')
        vs=R('.104')*R('.069')*c+2*li*h**R('4.5')*Y+(1+Bf*h**3)*H0*Z
        a0=vs/R('.104')
        p0=(F+R('.157')*(1+Bf*h**3))*H0*Z+R('.012')*c+(lj+R('.157')*li)*2*h**R('4.5')*Y
        pc=p0**2/R('.104')+cst*a0**2
        mix=p0*pb/R('.104')+cst*a0*ab+q*q*dm*cross*H0*E.sqrt()
        margin=mass-cost0-cost1-cost2-c3*j*j-pc-(q*ell+mix)**2/gap
        return margin,j,mass,cost0,cost1,cost2,c3*j*j,vol,fee,iv,ell,pc,mix,(q*ell+mix)**2/gap
    best=R(1)
    for i in range(mesh):
        for k in range(mesh-i):
            val=bound(R(i+1)/mesh,R(k+1)/mesh,R(mesh-i-k)/mesh)
            if val[0].lower()<best:
                best=val[0].lower();point=i,k;record=val
    print('margin',n,point,*[v.str(6) for v in record],flush=True)
    return best
    
if __name__=='__main__':assert scalar(7,160,5)>R(".0285")


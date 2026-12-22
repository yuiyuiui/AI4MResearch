"""Closed triangle interval tests on the new comparison of disk and regular modes."""
from flint import arb as R,ctx,arb_poly as Poly
from math import comb,factorial as fac
from balance_phase import dk,moment
from shared_phase import dual
from hexagon_weights_bound import caps
from adj6_refined import rows
from functools import lru_cache
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
rt=R(2).sqrt()
q=R('.395')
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
    m=[raw[i][0] for i in [0,1,2]]
    assert m[2]>m[1]>m[0]>0
    d=[max([R(0)]+[x[1].upper() for x in raw[i:j]]) for i,j in [(0,1),(1,min(4,cut-1)),(4,cut-1)]]
    p=[w(3)/moment(0,n,2),max((w(k+1)/moment(0,n,k)).upper() for k in range(3,5)),charge(4),charge(4)]
    def ip(k):return 2*rt*L.sqrt()/n*(sum((n**3*w(n*l+1)).sqrt()/(l*(l-R(k)/n)) for l in range(1,21))+2*R(180).sqrt()/n**2*2/(9*R(20)**R('4.5')))
    i2=ip(2)
    cterm=2*rt*L.sqrt()/n
    def factor(l):
        return max(((1-R(k*k)/25).sqrt()/(l-R(k)/n)).upper() for k in range(1,5))
    idg=cterm*(sum((n**3*w(n*l+1)).sqrt()*factor(l)/l for l in range(1,21))+2*R(180).sqrt()/n**2*2/(9*R(20)**R('4.5')))
    counter=100
    pd=2*n**6*sum(l*(w(n*l)/(n*l-1)**2-w(n*l+2)/(n*l+1)**2) for l in range(1,counter+1))
    pd+=360*R(n)**(-3)*(R(6)/5)**2/(7*R(counter)**7)
    pd/=R('6.310')
    print('split',*[u.str(8) for u in [*d[:2],*p[:3],s,iv,i2,idg,pd]],flush=True)
    check=[*d[:2],*p[:3],s,iv,i2,idg,pd]
    assert all(x<R(v) for x,v in zip(check,['.008434','.004129','.0341','.0445','.0227','.00978','.0301','.0153','.0194','.01249']))
    return check
h=R(1)/6
H0=h**R('2.5')
mg=R('14.69')
A=R(1)/R('5.78319')
B=R('.0682')
E=R('.5321')
D=R('1.293')
J=R('.352')
L=R('.176')
def prerequisites():
    n=6
    assert A>R('.1729')
    assert A-q*(1/R('5.78318')+16*h**5)>R('.1037')
    assert R('.175')>1/R('5.78318')+16*h**5
    assert R('.174')*q<R('.069')
    assert 1+R('.46')**2/R('.1037')<R('3.042')
    M=1/R('5.78318')+R('3.042')*(D*H0)**2
    assert M<R('.174')
    assert n**5*moment(0,n,2)>98
    assert ((1+(E/98).sqrt()+(E/R('6.31')).sqrt())/(2*R('6.31'))).sqrt()<R('.33')
    H=R('2.626')
    fr=R('.755')
    gr=R('1.993')
    assert 1+fr*h**3<R('1.004') and 6*H*h**3<R('.074')
    assert 1+gr*h**3+R('.157')*R('1.004')<R('1.170')
    assert (15+R('.157')*6)*H*h**3<R('.195')
    assert mg*R('.865')<R('12.71')
    ga=R('.233')+(1+R('.233')**2).sqrt()
    X=max(x[1] for x in caps)
    Y=max(x[2] for x in caps)
    b=(X+2*Y*ga)/1000
    K2=ga**2+b
    mb=1+b+8*h*(2*J).sqrt()*R('.204')*ga
    assert mb<R('2.65')
    mf=(1+fr*h**3)**2*mb+(2+2*fr*h**3+6*H*h**3)*(6*H*h**3*K2+rt*J.sqrt()*ga*h**2*6*R('.652'))
    ef=L*(6*R('.774')*h)**2
    dm=mf+R('.175')*ef
    dd=R('3.23')
    print('caps',*[x.str(9) for x in [M,K2,mb,mf,ef,dm]],flush=True)
    assert dm<dd
    assert ef*E*h**5<R('.001') and R('.1037')-dd*h**5*E>R('.103')
    assert q*M+(R('3.042')*D**2+dd*E)*h**5<R('.071')
    z0=(R('1.001')*(R('3.042')*D**2+dd*E)/R('.103')).sqrt()*H0
    g0=(R('5.822')**2+L*(6*R('.774'))**2*E).sqrt()
    g1=(R('15.898')**2+L*(mg*R('.874'))**2*E).sqrt()
    assert B+R('.174')*g0*g0*h**7<R('.263')**2
    assert 1+(mg-R('5.78'))*R('.263')**2<R('1.30')**2
    assert R('.071').sqrt()+1/R(40).sqrt()<R('.43')
    cross=R('.295')+(g0+R('1.30')*g1)*h**R('3.5')
    ab=R('.43')*D*H0/R('.103')
    pb=R('.555')*R('.43')*D*H0
    tau=q*(1+R('.070')+max(R(0),(q*M*mg-1).upper())-R('.393')*A*R('5.78'))
    cst=2*q*tau*(B-1/R(26))
    gap=R('.393')*(R('.1729')*(1-q*q)-tau*(1/R(26)+R('.174')*g0**2*h**7)-R('.607')*R('.071'))-pb**2/R('.103')-cst*ab**2-2*q*q*R('.174')*cross*z0
    print('z and mixed losses',*[x.str(9) for x in [z0,g0,g1,cross,ab,pb,tau,cst,gap]],flush=True)
    assert cst<R('.007') and cross<R('.36') and ab<R('.064') and pb<R('.00364')
    assert gap>R('.0344')
    harmonics(n,L,4)


def amin(*args):
    assert all(x.is_finite() for x in args)
    return min(x.upper() for x in args)
def amax(*args):
    assert all(x.is_finite() for x in args)
    return max(x.upper() for x in args)
def sq(x):
    assert x>=0
    return x.sqrt().upper()
def dec(num):return R(num)/1000
def resolvent(c,k,s,t):
    plain=(D+R('1.128'))*k
    z=plain+R('1.271')*c
    b=k+R('1.128')*c
    val=plain+R('.327')*c
    if s>0:
        z=amin(z,D**2/s)
        b=amin(b,D/s)
        val=amin(val,D**2/s)
        mid=(s+t)/2
        # Any finite subfamily gives upper bounds.
        for factor in (350,500,650,800,950):
            a=mid*dec(factor)
            assert 0<a<1
            lam=(1+a*a)/(2*a)
            w=a*(a+c*t)/(1+a*c*t)
            assert 0<w<1
            r=2*a/(1-a*a)*(R('1.271')+2*w*(R('.327')+w*(R('.127')+w*(R('.062')+R('.034')*w/(1-w)))))
            u=(D**2+R('1.270')-(k*mid)**2)/(2*r)
            alpha=max(R(0),min(lam.lower(),u.lower()))
            assert 0<=alpha<=lam
            A=(lam-alpha)*D**2-R('1.270')*alpha+alpha**2*r
            B=alpha*k*k
            val=amin(val,amax(A/s+B*s,A/t+B*t))
    assert min(z.lower(),b.lower(),val.lower())>0
    v=R('.105')*c+(H0*(R('1.004')*val+R('.074')*z)+rt*R('4.59')*h**R('4.5')*b)/R('.103')
    p=R('.014')*c+H0*(R('1.170')*val+R('.195')*z)+rt*(R('12.71')+R('.157')*R('4.59'))*h**R('4.5')*b
    return v,p

unit=R(1)
def estimate(bounds,u0,u1):
    x0,x,y0,y,s,t=bounds
    z=unit-x0-y0
    assert z>0
    g0=R('.038') if u1<=R(1)/2 else R('.044')
    j2=amin(1-R('.88')*x0-R('.66')*y0,(sq(R('.038')*x+R('.132')*y)+sq(z))**2)
    j=sq(amin(g0/R('.044'),j2*R('.074')/R('.044')))
    jf=amin(sq(j2),R('.775')*j)
    a=R('.233')*j
    ga=a+sq(1+a*a)
    w=amin(t*t*(x+y),R('.4504'))
    _,xx,yy,vv,uu=next(row for row in caps if dec(row[0])>=w)
    b1=dec(xx)+2*dec(yy)*j*ga
    k=sq(ga*ga+b1)
    t0=sq(w/R('.505'))
    l2=R('.2723')-R('.0126')*t0
    l3=R('.3173')-R('.0189')*t0
    ld=R('.3475')-R('.0327')*t0
    lo=R('.3458')-R('.0256')*t0
    lz=min((ld+(lo-ld)*u).lower() for u in [u0,u1])
    assert l2<l3<lz
    mass=lz+(l2-lz)*x+(l3-lz)*y
    cost0=h**3*(R('.394')*(1+b1)+R('1.44')*ga*ga+8*h*sq(2*J)*R('.204')*R('3.432')*j*ga)+6*h**5*R('2.65')
    cost1=R('.039')*j*j
    def charge(row):
        d,a2,a3,a4,dd,do=row
        b=R(dd)+(do-dd)*(u0 if do<dd else u1)
        v=max(a3,a4)
        return d*jf*jf+b+(a2-b)*(x if a2>=b else x0)+(v-b)*(y if v>=b else y0)
    adj=amin(*[charge(row) for row in rows])/100000
    cost2=rt*h*h*2*R('.847')*mg*(R('.00582')*jf*ga+adj)
    vol=rt*h**4*sq(vv+2*uu*j*ga)
    fee=sq(J)*h*(R('.092')+R('5.15')*h*h)
    d2,d3=R('.008434'),R('.004129')
    c2=sq(R('.68')*d2+8*R('.0341')/625)
    c3=sq(R('.28')*d3+32*R('.0445')/625)
    pz=R('.01249')+(R('.0227')-R('.01249'))*u1
    linear=sq(d2*x+d3*y+2*pz*z/25+(2*L*R('.00978')/25+R('.0194')**2)*j*j+2*j*(R('.0153')*c2*sq(x)+R('.0301')*c3*sq(y)))
    ell=linear+vol+fee*j
    c=R('.33')*sq((1-u0)*z)
    aa,pp=resolvent(c,k,s,t)
    pc=pp**2/R('.103')+R('.007')*aa**2
    mix=pp*R('.00364')/R('.103')+R('.007')*aa*R('.064')+q*q*R('3.23')*R('.36')*H0*t
    res=(q*ell+mix)**2/R('.0344')
    answer=(mass-cost0-cost1-cost2-pc-res,mass,cost0,cost1,cost2,vol,linear,ell,pp,aa,pc,mix,res)
    assert all(x.is_finite() for x in answer)
    return answer

def check(a,b,cut=R('.003')):
    v0,v1=R(a)/8,R(b)/8
    cells=0
    leaf=0
    depth=0
    best=R(10)
    def visit(box,level):
        nonlocal cells,leaf,depth,best
        if box[0]+box[2]>=1:return
        cells+=1
        score=estimate(box,v0,v1)
        if score[0]>cut:
            best=min(best,score[0].lower())
            depth=max(depth,level)
            leaf+=1
            return
        if level>=31:
            print('unresolved',*[str(x.str(8)) for x in box],*[x.str(7) for x in score],flush=True)
            raise ValueError
        i=max((0,2,4),key=lambda k:(box[k+1]-box[k])*(2 if k!=4 else 1))
        c=(box[i]+box[i+1])/2
        visit(box[:i+1]+[c]+box[i+2:],level+1)
        visit(box[:i]+[c]+box[i+1:],level+1)
    visit([R(0),R(1),R(0),R(1),R(0),R(3)/4],0)
    print('v eighths',a,b,'visited',cells,'passed',leaf,'depth',depth,'margin',best.str(7),flush=True)
    assert best>cut
if __name__=='__main__':
    prerequisites()
    for a,b in [(0,2),(2,4),(4,8)]:check(a,b)


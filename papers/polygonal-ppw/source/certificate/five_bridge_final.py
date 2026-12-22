"""Linearization of the normalized five-vertex chart at the centered disk map."""
from pentspec_cover import R, ctx, sources, printrow
if not __debug__:
    raise RuntimeError('assertions required')

one=R(1)
two=R(2)
five=R(5)
pi=R.pi()
q2,q3,qd=sources()[0]
q=[a for a,c in (q2,q3,qd)]
s=[a for c,a in (q2,q3,qd)]
I=R('1.497')
# Range of e=sqrt(E).
e0=R('.32')
tmax=(4/q[2]).sqrt()
trms=(1/q[2]).sqrt()
m23=(1/q[0]+1/q[1]).sqrt()
m4=(5/(2*I)).sqrt()
m2=1/q[0].sqrt()
m3=1/q[1].sqrt()
p3=m3/(1-(e0*m2)**2)
den=(1-(e0*m2)**2)*(1-(e0*p3)**2)
# asin(t)<=t/sqrt(1-t^2).
m4tail=(e0*m2**2+e0**2*p3*m2*m3)/den
amax=m4/den+m4tail
arc=two/5*((m23**2/(1-(e0*m2)**2)**2+(m4/den)**2).sqrt()+m4tail)/(1-(amax*e0)**2).sqrt()
assert 5*arc*e0<2*pi
assert arc<R('.64')
printrow('angle, turn sup and rms, m4',arc,tmax,trms,m4)
# Average coefficients on rays to the five prevertices.
def beta(x,y):
    return x.gamma()*y.gamma()/(x+y).gamma()
R0=beta(one/5,R(3)/5)/5
L=4096
coeff=[None]
for k in range(1,4):
    w=beta(R(k+1)/5,R(3)/5)/(5*R0)
    T=(k-1)*w
    D=R(0)
    for l in range(L):
        D+=2*w/(k+5*l)
        w*=R(k+1+5*l)/(k+4+5*l)
    # 2w_j/(k+5j)=(2/3)(1+4/(k+5j))(w_j-w_{j+1}).
    lo=D+two/3*w
    hi=lo+R(8)/(3*(k+5*L))*w
    D=lo.union(hi)
    assert 0<D<R(['1.32131','.58381','.37670'][k-1])
    if k==1:assert T.is_zero()
    if k==2:assert 0<T<R('.41132')
    if k==3:assert 0<T<R('.66553') and abs(D-T/2)<R('.04394')
    a=((5-k)*D-T)/5
    b=(k*D+T)/5
    assert a>0 and b>0
    coeff.append((a,b))
    printrow('linear k '+str(k),D,T,a,b)


def compute(e,A,dmax=R(1)):
    trms=(dmax/q[2]).sqrt()
    tmax=2*trms
    arc=R('.64')
    delta=2*e*arc
    def eig(j):
        y=pi*j/5
        f=y.sin()**-2
        return 2*((y+delta/2).sin()**-2-f+delta*f/y.tan())/(delta**2)
    u,v=eig(1),eig(2)
    c=(5-five.sqrt())/2
    d=5-c
    p=c*u+d*v
    w=d*u+c*v
    r1=(50*A/p).sqrt()
    r2=(50*A/w).sqrt()
    assert r1>r2>0 and delta<pi/5 and u>0 and v>0
    err1=trms*r1+r1**2*(1+tmax*e)/2
    # RMS of the two real classes of turn variations and angular errors.
    def pairing(div=128):
        limit=min(trms.upper(),(r1+two.sqrt()*err1*e).upper())
        mx=R(0)
        for i in range(div):
            a=R(i)/div*limit
            b=R(i+1)/div*limit
            d=(trms**2-a*a).sqrt()
            req=max(R(0),(a-two.sqrt()*err1*e).lower())
            t=r2*(1-(req/r1)**2).sqrt()
            mx=max(mx,((D1**2*b**2+(D2*d+T2*t)**2)/2).sqrt().upper())
        return mx
    D1,D2,D3=coeff[1][0]+coeff[1][1],coeff[2][0]+coeff[2][1],coeff[3][0]+coeff[3][1]
    # T_j = 5 B_j - j D_j
    T2,T3=5*coeff[2][1]-2*D2,5*coeff[3][1]-3*D3
    assert D1>0 and D2>0 and D3>0 and T2>0 and T3>0
    lin=pairing()
    shear=(D3*trms+T3*r2)/two.sqrt()
    printrow('energy, angle, r1, r2, lin, sh',e,A,r1,r2,lin,shear)
    # Radial quadrature in ell=-log(1-r)
    mass=five.sqrt()*trms
    span=(5*(arc**2+r1**2)).sqrt()
    rms=R(10).sqrt()*r1
    Q=two/5
    def bound(r,L):
        d=2*(pi/5-arc*e).sin()
        den=(1-r)**2+r*d*d
        b=Q*(r/den.sqrt()*mass*rms+(1+tmax*e)*r/den*span*rms/2)
        D=[2*r**j/j+Q*L for j in range(1,5)]
        v=((D[0]**2+D[3]**2)/2).sqrt()*trms+r1+e*b
        return b,v
    # upper density exp(-.6 L) / (1+r+...+r^4)^.4
    ar=R(0)
    T=32
    N=64
    for j in range(T*N):
        l=R(j)/N
        t=l+1/R(N)
        r=1-(-l).exp()
        g=(sum(r**i for i in range(5)))**(-Q)
        r=1-(-t).exp()
        y=t-(sum(r**i for i in range(5))).log()
        b,v=bound(r,y)
        ar+=(-R('.6')*l).exp()*g*(b+v*v*five.sqrt()*((five.sqrt()*e*v).exp()-1-five.sqrt()*e*v)/(five.sqrt()*e*v)**2)/N
    b,v=bound(R(1),R(T))
    z=R('.6')-five.sqrt()*e*Q*trms
    assert z>0
    ar+=(-R('.6')*T).exp()*(b/R('.6')+five.sqrt()/2*(five.sqrt()*e*v).exp()*(v*v/z+2*v*Q*trms/z**2+2*(Q*trms)**2/z**3))
    ar/=R0
    base=1-e*shear
    num=lin*e
    assert base>two.sqrt()*ar*e*e
    # denominator mean and third harmonic are separate error components.
    printrow('error, num and base, normalized cut',ar,num,base,num+ar*e*e*R('1.02').sqrt()-base/10)
    return num+ar*e*e*R('1.02').sqrt()-base/10,r1

def low(e,x,d,alpha,f=R(0)):
    A=alpha*(1-R('.9')*x)
    assert e<=e0 and ((5*e*e<R('.4') and alpha>R('.0269')) or (5*e*e<R('.75') and alpha>R('.0289')))
    budget,r1=compute(e,A,d)
    m2=R('.0291')
    m3=e*((1-x-f)/q[1]).sqrt()
    m4=e*((1-x)*5/(2*I)).sqrt()
    vmax=1+2*(d/q[2]).sqrt()*e
    l5=1-R('12.5')*vmax*(r1*e)**2
    u7=m2+5*(vmax).sqrt()*r1*e
    z5=two*l5/5-two*m2*m3/3
    z7=two*u7/7+two*m2/5+(m3*m4+m2*m2*m3)/3
    b=z5-R('.803')*two*m3/3-R('.332')*z7
    delta=max(R(0),b.lower())**2*R('5.71')
    assert delta<R('2.06')
    e2=R('36.195')*((R('2.06')-delta)/(R('.0227')*3125))**2
    printrow('test point',x,d,e,A,budget,e2,x*e*e)
    return budget,e2.upper()
assert s[0]<R('36.195')
assert low(R('.16'),R(0),R(1),R('.027'))[0]<0

for d,e in [(80,168),(60,180),(50,190),(40,200),(30,215),(25,225),(20,235),(15,248),(10,265),(5,280)]:
    cost=low(R(e)/1000,R(0),R(d)/100,R('.027'))[0]
    printrow('diagonal test',R(d)/100,R(e)/1000,cost)
    assert cost<0
x=R('.37')
for i in range(0,63,4):
    d=R(i+4)/100
    f=R(i)/100
    z=R('.0307')
    for j in range(5):
        e=(z/x).sqrt().upper()
        alpha=R('.027') if 5*e*e<R('.4') else R('.029')
        cost,z=low(e,x,d,alpha,f)
        if cost<0:break
    printrow('final cut',f,d,R(j+1),e,cost)
    assert cost<R('-.000043')
print('low-moment and overall tests passed')


"""Conditional row estimate at counts 15 through 17."""
from balance_phase import R,ctx,D
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError("assertions required")
n=15
A=R('7.92')
B=R('2.34')
d=R('.58')
pi=R.pi()
h=R(1)/n
f=R('1.2')*h
mesh=64
deg=R('.993')*pi*d
assert n*(pi*d/n).sin()>deg
delta=deg**2
aa=[R(0)]*(4*mesh+1)
bb=[R(0)]*(4*mesh+1)
C=R(0)
for i in range(10*D):
    t=R(i)/D
    v=R(i+1)/D
    w=R(8)/3*max((1-f*v).lower(),(-2*f*v).exp().lower())
    val=w*t**7/(D*v.sinh()**2)
    k=min(4*mesh,i*mesh//D)
    aa[k]+=val
    bb[k]+=val/(delta+v*v)
    if 3*D<=i<4*D:C+=w*t**4/D
for k in range(4*mesh-1,-1,-1):
    aa[k]+=aa[k+1]
    bb[k]+=bb[k+1]
# short-gap cost, lower Riemann bound
co=[]
for j in range(42):
    v=d+R(j)/100
    sinc=(pi*(1-v)).sin()/(pi*(1-v))
    Q=R(0)
    for i in range(10*256):
        s=R(i)/256
        t=R(i+1)/256
        w=R(8)/3*max((1-f*t).lower(),(-2*f*t).exp().lower())
        Q+=w*s**7/(256*t.sinh()**2*(t*t+pi*pi*(v+R('.01'))**2))
    co.append((Q*sinc**2).lower())
Q=B/(1-B/(2*A))/min(co)
print('short',min(co).str(8),Q.str(8))
assert Q<R('.512')
Q=R(".512")
weight=(1-(B/(2*A)).sqrt())**2
L=128
rows=[]
for k in range(1,L+1):
    w=(2*(2*Q/k).sqrt()+Q/k) if k<=7 else 4*(Q/k).sqrt()+2*Q/k
    rows.append((pi**2*k*k,w))
tail=(R(8)/3*Q.sqrt()/R(L)**R('1.5')+Q/L**2)/pi**2
def extra(t):return (sum(z*w/(t*t+z)**2 for z,w in rows)+tail)/2
r=[]
for j in range(8*mesh):
    t=R(j)/mesh
    v=t+R(1)/mesh
    C0=R(1)/3
    if j:C0=min(C0.upper(),((1/t.tanh()-v/v.sinh()**2)/(2*t)).upper())
    col=(C0+extra(t))/A
    if j<4*mesh:
        a=(t/t.sinh())**2 if j else R(1)
        b=a*((h*v).sinh()/(h*v))**2/((delta+t*t)*bb[j+1]*weight)
        val=max((a/aa[j+1]+col).upper(),b.upper())*v
    else:
        # Here t and v denote the left and right cell endpoints. Bound
        # r0(x)/x first on the entire cell, including the pair alternative.
        assert 4 <= t < v and C > 0 and weight > 0
        ratio=max((col+2/(C*t)).upper(), (2/(C*weight*t)).upper())
        val=ratio*v
    r.append([val/v,val,4*val/(v/2).tanh(),4*val/v.tanh()])
z=R(8)
val=max(((1/(2*z.tanh())+z*extra(z))/A+2/C).upper(), (2/(C*weight)).upper())
r.append([val/z,val,4*val/(z/2).tanh(),4*val/z.tanh()])
print('row',*[max(x.upper() for x in col).str(8) for col in zip(*r)])
assert C>296 and weight>R('.37')
assert R(4)/3*(R(120)/16*R(5).zeta()-f*R(720)/32*R(6).zeta())>A
assert 2*A*bb[0]*(pi*d).sin()**2/(pi*d)**2*R('.98')/(2*A+bb[0]*(pi*d).sin()**2/(pi*d)**2)>B
for col,b in zip(zip(*r),['.080','.094','.634','.375']):assert max(x.upper() for x in col)<R(b)
def refine():
    s=R(0)
    for i in range(8*mesh):
        t=R(i)/mesh
        v=R(i+1)/mesh
        for n1 in (15,):
            x=t/17;y=v/n1
            p=(1-R('1.5')*x+R('1.2')*x*x)-R(2)/3*x**3+R(2)/7*x**4
            da=max((-y).exp().lower(),(1-y*y).lower())
            z=p*y.exp()/da
            b=t/((2*t).exp()-1) if i else R('.5')
            s+=z*z*2*v**3*b*r[i][1]/mesh
    z=R(8)
    tail=R('.094')*R('2.01')*z**4*(-(2-4*h)*z).exp()/(2-4*h-4/z)
    print('primitive',s,tail,R(4)/3*(s+tail).sqrt())
    assert s+tail<R('.130') and R(4)/3*(s+tail).sqrt()<R('.482')
refine()

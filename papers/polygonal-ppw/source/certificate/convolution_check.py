"""Weighted Taylor test for losing a positive atom. See the corresponding derivation in the paper."""
import radius_certificate as old
from radius_certificate import R,ctx,reg,rho,rad,dual,dk
import hessian_check as hc
from flint import arb_poly
from contextlib import redirect_stdout
from io import StringIO
from math import comb
import numpy as np
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def benchmark(n,g):
    name={7:'trial_7_11_8.json',8:'trial_8_9_9.json'}[n]
    with redirect_stdout(StringIO()):
        hc.startcheck(name,560,250)
    assert hc.n==n
    b=(hc.V.Q-rho*hc.U.Q)*n**5
    assert b<g
    ctx.prec=164
    print(n,'regular upper',b.upper().str(9))
def trace():
    a=R(0)
    for k in range(2,128):
        a+=sum(R((-1)**l*comb(4,l))/(4*(k+l+1)**2) for l in range(5))/dk(k)[0]
    a+=R(60)/(R('.74')*2*128**2)
    print('trace upper',a.str(9))
    assert a<R('.86')**2
    assert all(2*(k+1)**3*dk(k)[0]>R('.74') for k in range(2,5))
    assert reg.value(3,R(40))>0
    assert rad.mu(1,1)>R('.0227')
    assert reg.A*rho*(1-rho)/30<R('.55')**2*reg.B**2

def rate(n,par):
    rm,xm,bm,zm,tm,wm=par
    r,x,b,z,t,w=[R(a)/m for a,m in zip(par,(1000,100,100,1000,100,100))]
    assert r>=R('.022')-R('1e-6') and x<R('.32')
    d=[R(0),R(0)]
    for k in range(2,128):
        u,v,q=dk(k)
        J=dual(k) if k<=12 else q/(k*k+13)
        cost=n**3*(v-(rho+x-(b if k==2 else 0))*u-2*J/r)
        assert cost>0,(n,par,k,cost)
        d.append(z*(-2*k*t/n).exp()/cost)
    if not zm:return r,x,b,z
    assert t>R('1.21') and z<R('1.7')
    # k>=128, f_k >= .27/(2(k+1)^3). Upper-bound weighted and raw tails.
    M,L=384,10
    def bound(k):return 2*z*(k+1)**3*(-2*k*t/n).exp()/(n**3*R('.27'))
    d += [bound(k) for k in range(128,M)]
    y=R('.10')
    assert ((y-2*t/n).exp()*(R(M+2)/(M+1))**3)<R('.84')
    D=sum(d)+bound(M)/R('.16')
    D1=sum(q*(i*y).exp() for i,q in enumerate(d))+bound(M)*(M*y).exp()/R('.16')
    a=D.sqrt()/n
    assert 0<a<R('.65')
    d=arb_poly(d)
    p=arb_poly([1])
    rows=[]
    for j in range(1,L+1):
        p=(p*d).truncate(M)
        u=j*j*n**(2*j-2)
        rows.append([p[k]/u for k in range(M)]+[(-M*y).exp()*D1**j/u])
    tail=D.sqrt()*a**L/((L+1)*(1-a))
    weights=[max(q.upper() for q in row).sqrt() for row in rows[1:]]
    weights=[w]+[(1-w)*q/sum(weights) for q in weights]
    value=max(sum(q/u for q,u in zip(col,weights)).upper() for col in zip(*rows))
    a=1-R(1)/n
    S=4/a**2*sum((-2*a*t*j).exp()/j**2 for j in range(1,25))
    slack=S-(value.sqrt()+tail)**2
    assert slack>0,(n,par,slack)
    return r,x,b,z

params={7:[
(28,-20,40,1515,138,92),(28,-8,40,1230,130,92),(28,4,40,900,122,94),
(34,8,40,830,122,94),(34,12,60,686,122,96),
(40,-20,40,1542,138,94),(40,8,40,870,122,92),(40,12,60,743,122,94),
(46,4,40,992,130,92),(46,12,60,777,122,94),
(52,8,40,906,130,92),(52,16,60,671,122,94),
(58,16,60,695,122,94),(64,16,60,712,122,92),
(70,16,60,723,122,92),(90,-20,40,1575,145,94),
(90,12,60,840,130,92),(90,20,60,623,122,92)
],8:[
(34,-20,40,1550,145,94),(34,4,40,1000,138,94),
(46,-8,40,1290,138,94),(46,12,60,830,130,92),
(58,12,60,840,138,94),(64,20,60,640,122,92),
(90,-20,40,1570,145,94),(90,20,60,660,130,92)]}
coarse=[(28,26,30,0,0,0),(34,28,25,0,0,0),(40,30,23,0,0,0),(46,31,21,0,0,0),(52,31,20,0,0,0)]

def check(n,m):
    g=R('.995' if n==7 else '1.005')
    benchmark(n,g)
    H=R(1)/(R(n)**5).sqrt()
    C=R('.155' if n==7 else '.138')
    eps=g*H**2/reg.B**2
    assert eps<R('.021' if n==7 else '.0084')
    cap=reg.A*((2*C*eps).exp()-1)/H**2
    M=reg.A+cap*H**2
    gap=reg.A-(rho+g*H**2/reg.A)*M
    assert cap<12 and gap>R('.1044') and M<R('.174')
    assert (M-gap).sqrt()+(R(1)/40).sqrt()<R('.422')
    assert M*(1-rho)<R('.107') and M-reg.B>R('.104')
    arr=[rate(n,p) for p in params[n]+coarse]
    # Floating dispatch of the test, followed by the one-sided ball computation.
    r,x,b,u=np.array([[float(q) for q in row] for row in arr]).T
    cu=dk(2)[0]
    worst=R(1)
    for i in range(m):
        d,D=R(7*i)/(2*m),R(7*(i+1))/(2*m)
        if d*d>cap:continue
        zz=np.arange(m)*11/m
        ps=float(H)*(1.02+.394*np.minimum(float(cap),float(D)**2+.174*(zz+11/m)**2)+.214*float(H)**2*((float(D)**2+.422*float(D)*(zz+11/m))/.104)**2)/.0227
        idx=(u[:,None]+np.minimum(x*float(d)**2,x*float(D)**2)[:,None]-r[:,None]*zz**2-b[:,None]*float(cu)*ps**2).argmax(axis=0)
        for j in range(m):
            z,Z=R(11*j)/m,R(11*(j+1))/m
            if d*d+gap*z*z>cap:continue
            rr,xx,bb,v=arr[idx[j]]
            N=1+R('1.10')*H*Z+R('1.64')*H**2*Z**2
            J=(D**2+R('.422')*D*Z)/R('.104')
            C=R('1.394')*J+R('1.28')*Z**2
            Q=(2-rho*N)*gap-reg.B-R('2.6')*H*D-rr
            P2=H*(g*M/reg.A+rho*min(cap.upper(),(D**2+M*Z**2).upper())+R('.214')*H**2*J**2)/R('.0227')
            val=v+min((xx*d*d).lower(),(xx*D*D).lower())+min((Q*z*z).lower(),(Q*Z*Z).lower())-bb*cu*P2**2
            val-=R('1.72')*H*D*D*Z+rho*(N-1)*D**2+R('.107')*H**2*C**2+g*M/reg.A*N
            if val.lower()<worst:
                worst=val.lower()
                where=[i,j,int(idx[j])]
    print(n,m,'cap',cap.str(9),'gap',gap.str(9),'margin',worst.str(9),where,flush=True)
    assert worst>0
if __name__=='__main__':
    trace()
    check(7,128)
    check(8,128)


from shared_phase import R,ctx,rho,dk,reg,rad,D
from math import factorial
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def moment(j,n,k):return dk(k)[j]-k*k*((n-k)*(dk(n-1)[j]/(n-1)**2-dk(n+1)[j]/(n+1)**2)+dk(2*n-k)[j]/(2*n-k)**2)
def test(n,gs,ws):
    gap,wt=R(gs),R(ws)
    l=R.pi()*gap
    L=64
    c=[R(0)]*(4*L+1)
    e=[R(0)]*(4*L+1)
    b=R(0)
    delta=(l*R('.994'))**2
    last=R(0)
    assert n*(l/n).sin()>delta.sqrt()
    f=R('1.2')/n
    for j in range(D*10):
        s=R(j)/D
        v=s+R(1)/D
        w=R(8)/3*max((1-f*v).lower(),(-2*f*v).exp().lower())
        val=w*s**7/(D*v.sinh()**2)
        b+=val*(l.sin()/l)**2/(v*v+l*l)
        i=min(j*L//D,4*L)
        c[i]+=val
        e[i]+=val/(v*v+delta)
        if 3*D<=j<4*D:last+=w*s**4/D
    I=lambda k:R(2)**(1-k)*factorial(k)*R(k).zeta()
    A=R(4)/3*(I(5)-f*I(6))
    h=R(1)/n
    print(n,'diagonal, gap, cost, last',*[d.str(7) for d in [A,b,2*A*b/(2*A+b),last]])
    b0=b
    assert last>200
    for i in range(len(c)-2,-1,-1):
        c[i]+=c[i+1]
        e[i]+=e[i+1]
    rows=[]
    for j in range(4*L):
        t,v=R(j)/L,R(j+1)/L
        u=(1 if j==0 else (t/t.sinh())**2)
        a=u/c[j+1]
        b=u*((h*v).sinh()/(h*v))**2/((delta+t*t)*e[j+1]*wt)
        r=(1/(6*gap**2)+R(1)/6)/A
        if j>0:r=min(r.upper(),((1/(2*gap*(t/gap).tanh())-v/(2*v.sinh()**2))/(A*t)).upper())
        q=max((a+r).upper(),b.upper())
        jac=4*q*v/(v/2).tanh()
        rows.append([q,q*v,jac,4*q*v/v.tanh(),4*a*v/(v/2).tanh()])
    print("max r0/t, r0, J, K, L",*[max(x.upper() for x in col).str(7) for col in zip(*rows)])
    print("high r0", (1/(2*gap*A*(4/gap).tanh())+2/last).str(7))
    if n in (18,20):
        if n==20:
            assert A>R('8.53') and b0>R('1.95') and 2*A*b0/(2*A+b0)>R('1.66') and last>326
            bounds=['.072','.097','.59','.39']
        else:
            assert A>R('8.33') and 2*A*b0/(2*A+b0)>R('2.18') and last>316
            bounds=['.081','.105','.66','.422']
        far=max((1/(2*gap*A*(4/gap).tanh())+2/last).upper(),(2/(last*wt)).upper())
        for row in rows+[[far/4,far,4*far/R(2).tanh(),4*far/R(4).tanh()]]:
            assert all(x<R(b) for x,b in zip(row,bounds))
    print("mass" ,*[(moment(1,n,k)/moment(0,n,k)-R('.394')).str(6) for k in [2,3,4,5,6,8,10,12,n-2]])
if __name__=='__main__':
    for x in [(18,'.61','.41'),(20,'.65','.47')]:
        test(*x)

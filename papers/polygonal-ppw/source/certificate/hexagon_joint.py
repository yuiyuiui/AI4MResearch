"""The negative angular square and nonlinear volume, with paired low orders."""
from hexagon_regular import *
from hexagon_ade4 import env,D
def high(n):
    h=R(1)/n
    L,M=12,40
    c=reg.binomial(n,M+L)
    coef=(1+R('2.1')*h**3)/h
    data=[]
    for j in range(2):
        arr=[]
        lam=R(15 if j else 6)
        for l in range(1,L+1):
            values=[]
            for s in [-1,1]:
                m=((l+s*j*h)**2-lam*h*h).sqrt()
                assert m+2*h>=l or n==6 and j==1 and l==1 and s==-1
                u=m+l+2*h
                x=sum(c[d]*c[d+l]/(u+2*d)**2 for d in range(M+1))
                y=sum(c[d]*c[d+l]/(2*(u+2*d)) for d in range(M+1))
                tail=h*h*(4*h).exp()
                x+=tail*R(M)**(4*h-3)/(3-4*h)
                y+=tail*R(M)**(4*h-2)/(2-4*h)
                values.append((coef*x,coef*y,m-h))
            arr.append(values)
        data.append(arr)
    def hi(t,a,b,m):
        y=1/m-a/b
        if y.upper()<=t.lower():return ((a+b*t)*(-m*t).exp()).upper()
        return ((a+b*y)*(-m*y).exp()).upper()
    m=((1-h)**2-15*h*h).sqrt()
    sigma=h+R('.35')
    assert m>sigma
    f0=60*h**3/(m+sigma)
    assert 15*((n-1)**(-R(2))+4*h*h/(n-1))<1
    tail=coef*h*4*(2*h).exp()*((m-h-1).exp()/(m-h)/4*R(L)**(-2+2*h)/(2-2*h)+h/2*R(L)**(-1+2*h)/(1-2*h))
    def bounds(t):
        ar=[]
        for xs in data:
            z=[sum(hi(t,*v) for v in pair) for pair in xs]
            ar.append([z[0],z[1],sum(z)+tail*min(R(1),(2*(-(L+1)*(m-h)*t/2).exp()).upper())])
        return [max(v).upper() for v in zip(*ar)]
    u,v,w=bounds(R(0))
    feedback=w*f0/(1-f0)
    print(n,'high',*[z.str(8) for z in [u,v,w,feedback,feedback+w,tail]],flush=True)
    return bounds,feedback,feedback+w


if not __debug__:raise RuntimeError('assertions required')
ctx.threads=1

"""Bound the nonconstant regular sectors by summing their Green kernels.
The angular trial comes from five18.json with the documented normalizations.
"""
from five18_regular import *

def upper(z,i,D=160):
    n=5
    h=R(1)/n
    M=18
    assert (1/z.Q<R(6 if i==0 else 15))
    assert max(z.f)==i+5*M and min(z.f)==i-5*M
    c=reg.binomial(n,D)
    assert len(c)>=D+1
    lg=[None]+[R(j).log() for j in range(1,4*n*D+1000)]
    sg=1 if integral({0:z.f[i]})>0 else -1
    def contribution(l):
        f=z.f[n*l+i]
        co=[(j,v*sg) for j,v in enumerate(f.coeffs()) if not v.is_zero()]
        @lru_cache(None)
        def val(k):
            return sum(x*lg[1+k+t] for t,x in co)
        a=b=R(0)
        for j in range(D+1):
            v=val(n*j)
            for p in range(j+1):
                w=l+2*p-j
                if w==0:continue
                k=abs(n*w+i)
                g=(val(n*j+2*k)-v)*c[p]*c[j-p]/(2*k)
                a+=g
                if abs(w)>M:b+=g
        return a,b
    a,b=[sum(t) for t in zip(*(contribution(l) for l in range(-M,M+1)))]
    tail=z.sup*2*h*h/D
    # Integral of the largest regular weight against exp(-y).
    wt=h*h.gamma()*h.gamma()/(2*h).gamma()
    err=z.eps*R(2).log().sqrt()*wt
    f=R(n)**3/R(2).sqrt()
    print(i,'trial, tail, error, total, high',*[x.str(10) for x in (a*f,tail*f,err*f,(a+tail+err)*f,(b+tail+err)*f)],flush=True)
    return (a+tail+err)*f

if __name__=='__main__':
    bt.regular(5)
    for i,z in enumerate([hc.U,hc.V]):
        v=upper(z,i)
        assert v<[R('1.845'),R('2.123')][i]
    h=R(1)/5
    assert 1+R('2.365')*h**3<R('1.019')
    assert 2*h*(2*h).exp()<R('.60')
    assert (1-2*h).gamma()*(R(19)/18)**(1-2*h)<R('1.56')
    alpha=R('.97')
    assert ((19-h)**2-15*h*h).sqrt()-h>19*alpha
    coef=R('1.019')*R('.60')*R('1.56')/(2*h*(2-4*h))*(alpha-1).exp()/alpha
    assert coef<2 and 60*h**3*R('2.123')<R('1.03')
    print('bounds on both tails',coef.str(9),(60*h**3*R('2.123')).str(9))


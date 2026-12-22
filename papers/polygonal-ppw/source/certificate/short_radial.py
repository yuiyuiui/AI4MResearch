"""Verify the sharpened radial comparison in the manuscript from the disk profiles."""
from ab_weights import R,ctx,vals,d,ab
from math import comb,factorial
import sys
ctx.prec=168
ctx.threads=1
if not __debug__: raise RuntimeError("assertions required")
def convexity(N):
    w=R(1)
    for j in range(N):
        x=(R(2*j+1)+R(0,1))/(2*N)
        f,df,ddf=vals(0,x)
        g,dg,ddg=vals(1,x)
        c=d*g/f
        dc=(d*dg-c*df)/f
        ddc=(d*ddg-c*ddf-2*dc*df)/f
        assert ddc>0
        w=min(w,ddc.lower())
    print('convexity',N,w)
def series2(i):
    z=[R(1)]
    for j in range(1,37): z.append(-ab[i]*z[-1]/(4*j*(j+i)))
    assert abs(z[-1])<R('1e-38') and sum(abs(c) for c in z)<50
    return [sum(z[j]*z[k-j] for j in range(max(0,k-36),min(k,36)+1)) for k in range(73)]
coeff=[series2(i) for i in range(2)]
def raw(i,k):
    return sum(c/(k+i+j+1) for j,c in enumerate(coeff[i]))+R(0,'1e-34')
def mu(i,k):
    return raw(i,k)/raw(i,0)/ab[i]
rho=ab[0]/ab[1]
def check(C):
    w=R(1)
    for l in range(3,51):
        k=l-1
        u=mu(1,k)-rho*mu(0,k)-R('.9')*sum((-1)**i*comb(4,i)*mu(0,k+i) for i in range(5))
        u*=2*l**3/(1-rho)
        y=2*l/C.sqrt()
        g=lambda m:1-(-y).exp()*sum(y**j/factorial(j) for j in range(m))
        v=g(3)-3*C*g(5)/(l*l)
        w=min(w,(u-v).lower())
    print('C',C,'min difference',w)
    assert w>0
if __name__=='__main__':
    convexity(int(sys.argv[2]))
    check(R('8.5'))

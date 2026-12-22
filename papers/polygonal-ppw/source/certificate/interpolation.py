"""Hermite envelope for the angular comparison, independent of spacing."""
from balance_phase import R,ctx,moment
if not __debug__:raise RuntimeError('assertions required')
ctx.prec=164
ctx.threads=1
def cell(n,E,s=1,D=512):
    # At t=1 for upper (+1), t=0 for lower (-1).
    N=n-1
    u=(-R(1)/n).exp() if s==1 else R(1)
    a=[u*i/D for i in range(D+1)]
    f=[(1-s*v**N)**2 for v in a]
    w=R(0)
    beta=R(0)
    for k in range(2,N):
        b=2*N-k
        g=1/(n**5*moment(0,n,k))
        p=R(0)
        last=R(0)
        for i in range(1,D+1):
            v=a[i]**k-R(k)/b*a[i]**b
            p+=(v-last)/f[i if s==1 else i-1]
            last=v
        w+=g*p*p
        beta+=g*(R(2)*k*(N-k)/N**2)**2
    t=R(N)/(2*n)
    return ((1-s*u**N)**(-R(4)/N)*(2*s*(E*w).sqrt()).exp(),R(4)/N+2*t/t.tanh()*(beta*E).sqrt())
def check():
    for n in range(15,32):
        if n<=17:e,w,b,v,r=map(R,['.262','1.54','.36','1.31','.395'])
        elif n<=19:e,w,b,v,r=map(R,['.193','1.75','.275','1.25','.325'])
        else:e,w,b,v,r=map(R,['.14','1.60','.225','1.21','.285'])
        W,B=cell(n,e)
        print(n,W.str(8),B.str(8))
        assert W<v and B<r
        for m in [1,2]:
            assert (v/w)**(3/r)*(2/(3-m*r)-R(2)/3)<2/(3-m*b)-R(2)/3
        assert W>1 and v<w and (2-r)*w>2
if __name__=='__main__':check()

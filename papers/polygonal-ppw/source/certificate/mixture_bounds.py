"""Scalar Arb enclosures in the coupled Green comparison."""
from sign_certificate import reg,R,ctx,rad,rho
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def ground():
    reg.P=28
    n=5
    c=reg.binomial(n,reg.P)
    for i,a in enumerate([reg.A,reg.B]):
        g=a-R('1.44')/[30,49][i]
        r=reg.residual(n,i,c)
        w=sum(c[m]**2*reg.moment(i,n*m) for m in range(1,reg.P+1))
        k=a+w+R(1)/(reg.P**2*n**5)+r/g
        err=(2-2*(1-r/g**2).sqrt()).sqrt()
        assert err<[R('.0272'),R('.0892')][i]
        assert k<[R('.1734'),R('.06875')][i]
        if i:assert a/k>R('.9906')
        print(i,'upper',k,'error',err,'relative',a/k)
    j=R('.412')+R('.36')*R('.037')*(1+1/R('1.2'))
    u=R(2).sqrt()*R('.16')*(R('.5')/144+R(2)/1728+R('.5')*R('.65')/100+2*R('.21')/1000)
    g=1+R(2).sqrt()/reg.A*((R('.1734')*j).sqrt()*R('.0272')+u)
    d=R('.9906')*(1-R('.0892')**2/2)/g
    print('ground factor',g,'ratio coefficient',d)
    assert g<R('1.077') and d>R('.915')
    for i in range(45):
        a=R(i)/20
        assert (4*a+3)/(8*a+12)+(-2*a-R('.1')).exp()>R('.4')
def linear():
    for N in (4,5,8,9,12,16,20,24,28,32):
        def L(i):
            return rad.mu(i,2)-4*(N-2)*rad.mu(i,N-1)/(N-1)**2+4*(N-2)*rad.mu(i,N+1)/(N+1)**2-4*rad.mu(i,2*N-2)/(2*N-2)**2
        s=L(1)/L(0)
        assert L(0)>0 and s>R('.68184')
        if N>=24:assert s>R('.72234')
        print(N,s.str(12))
if __name__=="__main__":
    ground()
    linear()


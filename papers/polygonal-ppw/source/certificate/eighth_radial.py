"""Polynomial regular means with Green remainder."""
from eighth_regular import *
def probe(n,z,i):
    a=[reg.A,reg.B][i]
    h=R(1)/n
    F=Poly([x for v in reg.series(i,reg.roots[i]) for x in [v,0]]).left_shift(i)*(2*a/reg.integral(i,0)).sqrt()
    prod=integral({0:z.f[i]*F})/a+R(0,'1e-32')
    T=spin(z.f,-i)
    if prod<0:prod=-prod;T=scale(T,-1)
    assert prod>R('.99') and integral({0:T[0]})>0
    lam=1/z.Q
    c=reg.binomial(n,100)
    p=F*(-1/a)
    for k,t in T.items():
        l=abs(k)//n
        g=Poly([])
        for m in range(81):
            g+=Poly([c[m]*c[m+l]]).left_shift((2*m+l)*n)
        p+=g*t*lam.mid()
    assert all(c.is_zero() for j,c in enumerate(p.coeffs()) if (j-i)%2)
    b=[v/((i+2*k+2)**2-i*i) for k,v in enumerate(p.coeffs()[i::2])]
    for j in range(len(b)-2,-1,-1):b[j]+=b[j+1]
    w=R(0)
    tail=2*h**4*(4*h).exp()*z.sup*R(80)**(4*h-3)/(3-4*h)
    assert 2*(R(2).zeta()-R(3).zeta())<1
    err=8*h**R('2.5')*z.eps
    D0=R(1)/[30,49][i]
    delta=(2-2*prod).sqrt()
    D1=(D0+(a-D0)*(delta+z.eps/2)**2).sqrt()
    K=R('.5') if i else R.pi()/R(12).sqrt()
    return Poly(b)*n**3,n**3*lam*((w+tail+err)/R(2).sqrt()+K*D1*z.eps)+R('1e-25')

def radial8():
    n=8
    a=row(n)
    h=R(1)/n
    g0,e0=probe(n,hc.U,0)
    g1,e1=probe(n,hc.V,1)
    q=hc.V.Q/hc.U.Q
    e0+=2*n**3*(1/hc.U.Q).rad()
    e1+=2*n**3*(1/hc.V.Q).rad()
    @lru_cache(None)
    def shift(i):return [g(Poly([R(i)/32,1])) for g in (g0,g1)]
    print('errors',e0.str(8),e1.str(8))
    def interval(x):
        r=x.sqrt() if x.lower()>0 else R(0).union(x.upper().sqrt())
        f=ab.vals(0,x)[0]
        G=r*ab.d*ab.vals(1,x)[0]/f
        i=round(float(x)*32)
        g0x,g1x=shift(i)
        def factor(g,e,y):return g(x-R(i)/32)*R(2).sqrt()*ab.u*y/f+R(0,e.upper())
        a=factor(g0x,e0,1)
        b=factor(g1x,e1,r)
        L=b*(2*G+b*h**3)-q*a*(2+a*h**3)
        return [a,b,b*G-a,L]
    z=list(zip(*(interval(R(i).union(R(i+1))/1024) for i in range(1024))))
    for w,a,b in zip(z,['-.603','-1.561','-.104','-.207'],['.603','1.561','.973','2.67']):
        assert min(j.lower() for j in w)>R(a) and max(j.upper() for j in w)<R(b)
    for w in z:print(min(j.lower() for j in w).str(8),max(j.upper() for j in w).str(8))
if __name__=='__main__':radial8()


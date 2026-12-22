"""First harmonics of the regular transport and derivative distance."""
from seventh_regular import *
n=7
h=R(1)/n
bt.regular(n)
def harmonic(z,i):
    a=[reg.A,reg.B][1-i]
    ui=1-i
    u=Poly([x for v in reg.series(ui,reg.roots[ui]) for x in [v,0]]).left_shift(ui)*(2*a/reg.integral(ui,0)).sqrt()
    f=z.f[i-n]
    if integral({0:z.f[i]})<0:f=-f
    p=(Poly([1,0,-1])*u*f)
    s=-sum(c*(R(l+n+1)/(2*n)).digamma() for l,c in enumerate(p.coeffs()))/2
    s=s*h**(-R('2.5'))/a
    e=R('6.5').sqrt()*z.eps/(1-i*h)/a+R('1e-22')
    return s+R(0,e.upper())
u=harmonic(hc.U,0)
v=harmonic(hc.V,1)
c=reg.binomial(n,100)
p=n**5*sum(c[j]**2*dk(n*j)[0] for j in range(1,len(c)))+2*(4*h).exp()*R(99)**(4*h-4)/(4-4*h)
print('f-u,g-v,derivative',u,v,p,p.sqrt())
q=hc.V.Q/hc.U.Q
A=reg.A
B=reg.B
rho=B/A
M=A.union(A+12*h**5)
eta=q*(B-q*M*rho)/(M-B)
print('joint',(A-q*M)*v-q*(B-q*M*rho)*u,eta,q+eta)
assert abs(u)<R('.069') and abs(v)<R('.095') and p<R('1.36')
assert 0<eta<R('.157') and q+eta<R('.553')
assert abs(A-q*M)*R('.095')+abs(q*(B-q*M*rho))*R('.069')<R('.012')


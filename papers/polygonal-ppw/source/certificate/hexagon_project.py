"""First harmonics of the regular transport and derivative distance."""
from hexagon_regular import *
n=6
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
M=A.union(A+16*h**5)
eta=q*(B-q*M*rho)/(M-B)
print('joint',(A-q*M)*v-q*(B-q*M*rho)*u,eta,q+eta)

bnd=2*(4*h).exp()*R(99)**(4*h-4)/(4-4*h)
assert 1/R('5.78319')<A<1/R('5.78318') and B<R('.0682')
assert A+16*h**5<R('.175')
assert q+eta<R('.555') and eta<R('.157') and eta>0
assert abs((A-q*M)*v-q*(B-q*M*rho)*u)<R('.014')
assert abs(u)<R('.105') and abs(v)<R('.147')
assert p-bnd>R('1.270') and p<R('1.271') and p.sqrt()<R('1.128')
for k in range(1,5):
    C=n**5*sum(c[j]*c[j+k]*dk(n*j+n*k//2)[0] for j in range(1,len(c)-k))+2*(4*h).exp()*R(99-k)**(4*h-4)/(4-4*h)
    assert C<R(['.327','.127','.062','.034'][k-1])
    print(k,C.str(9))


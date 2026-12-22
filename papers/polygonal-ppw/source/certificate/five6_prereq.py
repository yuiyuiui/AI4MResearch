"""First harmonics of the regular transport and derivative distance."""
from five18_regular import *
n=5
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
p0=n**5*sum(c[j]**2*dk(n*j)[0] for j in range(1,len(c)))
p=p0+2*(4*h).exp()*R(99)**(4*h-4)/(4-4*h)
print('f-u,g-v,derivative',u,v,p,p.sqrt())
q=hc.V.Q/hc.U.Q
A=reg.A
B=reg.B
rho=B/A
M=A.union(A+R('2.62')*h**5)
eta=q*(B-q*M*rho)/(M-B)
print('joint',(A-q*M)*v-q*(B-q*M*rho)*u,eta,q+eta)

bnd=2*(4*h).exp()*R(99)**(4*h-4)/(4-4*h)
for k in range(1,5):
    C=n**5*sum(c[j]*c[j+k]*dk(n*j+n*k//2)[0] for j in range(1,len(c)-k))+2*(4*h).exp()*R(99-k)**(4*h-4)/(4-4*h)
    print(k,C.str(9))



    assert C<list(map(R,['.383','.134','.074','.038']))[k-1]
assert R('1.159')<p0 and p<R('1.1595')
print('quantities',p0,p,(M-hc.U.Q)/h**5)
assert q>R('.393') and q<R('.396') and abs(M-hc.U.Q)<R('1.36')*h**5
print('precise',u.upper(),abs((A-q*M)*v-q*(B-q*M*rho)*u).upper(),eta.upper(),(q+eta).upper())
g0=(R('5.484')**2+R('.208')*(6*R('.716'))**2*R('.78')).sqrt()
g1=(R('15.626')**2+R('.208')*(R('14.69')*R('.866'))**2*R('.78')).sqrt()
q0=A-(A+R('.447')**2)*g0**2*h**7
g=R('.295')+(g0+R('1.30')*g1)*h**R('3.5')
c=((1+R('.0291')+(R('.779')/R('5.88336')).sqrt())/(2*R('5.88336'))).sqrt()
print('g, c, gap, area',g,c,(q0-q*M).lower(),(M+q*M-q0).upper())
print('D, mixed',R('.0682')+R('.174')*g0*g0*h**7,(1+(R('14.69')-R('5.78'))*R('.263')**2).sqrt(),R('.070')**R('.5')+1/R(40).sqrt())

assert u<R('.149') and abs((A-q*M)*v-q*(B-q*M*rho)*u)<R('.024')
assert 0<eta<R('.156') and q+eta<R('.552')
assert c<R('.345') and g<R('.393') and g0<R('5.76') and M<R('.1738')
assert A>R('.1729') and B<R('.0682') and A-B>R('.104')
assert A-q*M>R('.1039')
assert q0-q*M>R('.1039') and M+q*M-q0<R('.070')
assert R('.0682')+R('.174')*g0*g0*h**7<R('.263')**2
assert 1+(R('14.69')-R('5.78'))*R('.263')**2<R('1.30')**2
assert R('.070').sqrt()+1/R(40).sqrt()<R('.423')
assert 1+R('.874')*h**3<R('1.008')
assert 1+R('2.365')*h**3+R('.156')*R('1.008')<R('1.18')
assert 6*R('1.845')*h**3<R('.089')
assert R('14.69')*R('2.123')*h**3+R('.156')*R('.089')<R('.264')
assert R('14.69')*R('.854')<R('12.55')
# The ground factor is the exact rational 6 times .705, namely 4.23.
a=R('.396')
M0=R('.1738')
tau=a*(1+R('.110')+max(R(0),(a*M0*R('14.69')-1).upper())-R('.393')*R('.1729')*R('5.78'))
w=26*a*a/8/R('1.07')
extra=2*(a*tau+w)*(R('.0682')-1/R(26))
p=R('.423')*R('1.339')*h**R('2.5')
aa=p/R('.104')
bb=R('.552')*p
D=R('.393')*(R('.1729')*(1-a*a)-R('.607')*R('.070'))-a*tau*(1/R(26)+R('.174')*g0**2*h**7)-a*a/8-w*R('.174')*g0**2*h**7-bb**2/R('.1039')-extra*aa**2
fee=a*R('.416').sqrt()*h*(R('.119')+R('6.20')*h*h)
cross=a*a*R('1.36')*R('.393')*h**R('2.5')
print('tau_extra_aa_bb_gap_fee_cross',*[v.str(12) for v in (tau,extra,aa,bb,D,fee,cross)])


assert extra<R('.035123') and aa<R('.097424') and bb<R('.005593')
assert D>R('.015923') and fee<R('.018748') and cross<R('.0015')

"""Linearization of the normalized five-vertex chart at the centered disk map."""
from pentspec_cover import R, ctx, sources, printrow
if not __debug__:
    raise RuntimeError('assertions required')

one=R(1)
two=R(2)
five=R(5)
pi=R.pi()
q2,q3,qd=sources()[0]
q=[a for a,c in (q2,q3,qd)]
s=[a for c,a in (q2,q3,qd)]
I=R('1.497')
# Range of e=sqrt(E).
e0=R('.00345')
tmax=(4/q[2]).sqrt()
trms=(1/q[2]).sqrt()
m23=(1/q[0]+1/q[1]).sqrt()
m4=(5/(2*I)).sqrt()
m2=1/q[0].sqrt()
m3=1/q[1].sqrt()
p3=m3/(1-(e0*m2)**2)
den=(1-(e0*m2)**2)*(1-(e0*p3)**2)
# asin(t)<=t/sqrt(1-t^2).
m4tail=(e0*m2**2+e0**2*p3*m2*m3)/den
amax=m4/den+m4tail
assert q[2]>I and den>0 and amax*e0<1 and amax>m2 and amax>p3
arc=two/5*((m23**2/(1-(e0*m2)**2)**2+(m4/den)**2).sqrt()+m4tail)/(1-(amax*e0)**2).sqrt()
assert 5*arc*e0<2*pi
printrow('angle, turn sup and rms, m4',arc,tmax,trms,m4)
def moment_errors(u):
    return [k*trms*u+k*k*u*u*(1+tmax*e0)/2 for k in range(5)]
rm=arc
c=(q[2]-I)*2/5
d=2*I+c
r4=(five/d).sqrt()
for _ in range(3):
    err=moment_errors(rm)
    b4=(c/d).sqrt()*(4*err[1]+err[4])
    rm=two.sqrt()/5*(max(r4.upper(),m23.upper())+e0*(b4+((err[1]+err[4])**2+(err[2]+err[3])**2).sqrt()))
    printrow('rms tilt and m4 coefficients',rm,r4,b4)
assert rm<R('.30') and arc<R('.56')
rm=R('.30')
arc=R('.56')
err=moment_errors(rm)
b4=(c/d).sqrt()*(4*err[1]+err[4])
printrow('moment errors and m4 error',*err[1:],b4)

# Average coefficients on rays to the five prevertices.
def beta(x,y):
    return x.gamma()*y.gamma()/(x+y).gamma()
R0=beta(one/5,R(3)/5)/5
L=4096
coeff=[None]
for k in range(1,4):
    w=beta(R(k+1)/5,R(3)/5)/(5*R0)
    T=(k-1)*w
    D=R(0)
    for l in range(L):
        D+=2*w/(k+5*l)
        w*=R(k+1+5*l)/(k+4+5*l)
    # 2w_j/(k+5j)=(2/3)(1+4/(k+5j))(w_j-w_{j+1}).
    lo=D+two/3*w
    hi=lo+R(8)/(3*(k+5*L))*w
    D=lo.union(hi)
    a=((5-k)*D-T)/5
    b=(k*D+T)/5
    assert a>0 and b>0
    coeff.append((a,b))
    printrow('linear k '+str(k),D,T,a,b)
A1,B1=coeff[1]
A2,B2=coeff[2]
A3,B3=coeff[3]
linear=max((B1*r4).upper(),((A2**2+B3**2)/q[0]+(B2**2+A3**2)/q[1]).sqrt().upper())
um=[s[0]+6*s[2]/5,s[1]+4*s[2]/5,2*s[2]/5]
det=B2*B3-A2*A3
assert det>0
inv=max((um[2].sqrt()/B1).upper(),(((A3**2+B2**2)*um[0]+(A2**2+B3**2)*um[1])/det**2).sqrt().upper())
conv=((A1*err[1]+B1*err[4])**2+(A2*err[2]+B2*err[3])**2+(A3*err[3]+B3*err[2])**2).sqrt()
printrow('linear upper, reciprocal lower, conversion',linear,inv,conv)
assert linear<R('.272') and inv<R('22.754') and conv<R('.639')

# Uniform and rms bounds on the exponent along the five rays.
t1=2*pi/5
t2=4*pi/5
d1=1/(2*(t1/2-arc*e0).sin())
d2=1/(2*(t2/2-arc*e0).sin())
d0=(2*(d1*d1+d2*d2)).sqrt()
logs=(4*two.log()**2+((pi-t1)**2+(pi-t2)**2)/2).sqrt()
assert t1.sin()>R('.5')
delta=(5*(arc**2+rm**2)).sqrt()
delta2=R(10).sqrt()*rm
Q=two/5
mass=five.sqrt()*trms
H=arc+Q*(mass*logs+(1+tmax*e0)*d0*delta)
J=Q*tmax
H2=rm+Q*(mass*logs+(1+tmax*e0)*d0*delta2)
J2=Q*trms
quadratic=Q*(d1*mass*delta2+(1+tmax*e0)*d1**2*delta*delta2/2)
c0=R('.6')-J*e0
assert c0>0
exponential=(H*e0).exp()/(2*R0)*(H*H2/c0+(H*J2+H2*J)/c0**2+2*J*J2/c0**3)
error=quadratic+exponential
assert error<R('4.096') and error*e0**2<1
tot=error+conv
upper=(linear+(tot+B1*b4)*e0)/(1-error*e0**2)
lower=(1/inv-tot*e0)/(1+error*e0**2)
printrow('exponent sup and rms', H,J,H2,J2)
printrow('R0, quadratic, exponential, total',R0,quadratic,exponential,tot)
printrow('chart ratios and maximum x',lower,upper,upper*e0)
assert upper<R('.28857') and lower>R('.02761')
assert upper*e0<R('.000996') and five*R('.56')*e0<2*pi
print('Rounded chart bounds passed.')

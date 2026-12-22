"""One-sided ball arithmetic checks for regular comparisons. See the corresponding derivation in the paper."""
from functools import lru_cache
from flint import arb as R, ctx, __version__
import sys
ctx.prec = 180
ctx.threads = 1
print(sys.version.split()[0], __version__, ctx.prec, ctx.threads)
P = 28
LENGTH = 34
if not __debug__:
    raise RuntimeError("Assertions are required")

def series(i, lam):
    # i! (2/sqrt(lam))^i J_i(sqrt(lam)) on a rescaled radius.
    z = [R(1)]
    for m in range(1,LENGTH+1):
        z.append(-z[-1]*lam/(4*m*(m+i)))
    return z

def value(i, lam):
    z=series(i,lam)
    assert abs(z[-1])*2 < R("1e-36")
    return sum(z)+R(0,"1e-36")

roots=[]
for i, left in enumerate(["5.78318596294678452117","14.68197064212389325721"]):
    x=R(left)
    h=R("1e-20")
    assert value(i,x)>0 and value(i,x+h)<0
    roots.append(x+R(0,"1.01e-20"))
assert value(2,R(25))>0
assert value(0,R(30))<0 and value(1,R(49))<0 and value(4,R(49))>0
A,B=1/roots[0],1/roots[1]
coef=[]
for i, lam in enumerate(roots):
    z=series(i,lam)
    assert 2*abs(z[-1])<R("1e-37") and sum(abs(c) for c in z)<50
    u=[R(0)]*(2*LENGTH+1)
    for k,x in enumerate(z):
        for l,y in enumerate(z):
            u[k+l]+=x*y
    coef.append(u)

@lru_cache(None)
def integral(i, k):
    return sum(c/(k+i+m+1) for m,c in enumerate(coef[i]))+R(0,"1e-34")

def moment(i,k):
    return integral(i,k)/integral(i,0)/roots[i]

@lru_cache(None)
def gram(a,b,k):
    t=R(1)/(a+b)
    aa=R(1)/(a+k)
    bb=R(1)/(b+k)
    return t*aa*bb*((t+aa)*(t+bb)+t*t)

def binomial(n,count):
    c=[R(1)]
    for j in range(count):
        c.append(c[-1]*(j+R(2)/n)/(j+1))
    return c

# Radius from the integral of the derivative along a vertex radius.
c5=binomial(5,100)
assert sum(c/(5*m+1) for m,c in enumerate(c5))+R(1)/5*100**R("-0.6")/R("0.6")<R("1.2")
def residual(n,i,c):
    norm2=R(0)
    for m in range(-P,P+1):
        k=abs(m*n+i)
        terms=[((2*p+abs(m))*n+2,c[p]*c[p+abs(m)])
               for p in range(int(m==0),(P-abs(m))//2+1)]
        for l,(a,u) in enumerate(terms):
            for h,(b,v) in enumerate(terms[:l+1]):
                norm2+=(2 if l==h else 4)*u*v*gram(a,b,k)
    tail=(R(5)/2).sqrt()*R(8)/3/(R(n)**7*P**3).sqrt()
    return (norm2.sqrt()+tail)**2

def trial(n,i,c):
    base=(A,B)[i]
    low=sum(c[m]**2*moment(i,n*m) for m in range(1,P+1))
    high=low+R(1)/(P**2*n**5)
    sq=residual(n,i,c)-low**2
    gap=base+low-R("1.44")/(30,49)[i]
    assert sq>0 and gap>0
    return base+low,base+high+sq/gap

def enclosure(n):
    c=binomial(n,P)
    x,y=trial(n,0,c)
    l,h=trial(n,1,c)
    boost=R(0)
    for k in [n-1,n+1]:
        j=(n+k+1)//2
        z=R(k+2).sqrt()/(n*(j+1)*(j+2)*(j+3))
        boost+=z*z
    l+=boost*l/(l*l+boost)
    return l/y,h/x

previous=R(2)/5
for n in range(5,61):
    low,high=enclosure(n)
    assert low>B/A and high>=low
    print(n, low.str(13),high.str(13), 'lower separation', (previous-high).str(9),flush=True)
    assert previous>high, n
    previous=low
print("All consecutive reciprocal comparisons passed for n=4..59.")

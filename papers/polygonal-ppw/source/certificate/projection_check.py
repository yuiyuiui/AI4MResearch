"""Coercivity of the projected nonlinear moment. See the corresponding derivation in the paper."""
from sign_certificate import reg,R,ctx,rho
import math
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError('assertions required')
def partial(t):
    if t==0:return [R(0)]*5
    q=(-t).exp()
    def moment(i):
        return 4*((reg.A,reg.B)[i])*(1-(sum(c*q**(k+1+i)/(k+1+i) for k,c in enumerate(reg.coef[i]))+R(0,'1e-34'))/reg.integral(i,0))
    A=moment(0)
    B=moment(1)
    S=(B-rho*A)/(1-rho)
    def poly(u,m):
        return math.factorial(m)*(1-(-u).exp()*sum(u**j/math.factorial(j) for j in range(m+1)))
    b=R('2.125')
    r=min(t,1/b.sqrt())
    W=poly(r,2)-b*poly(r,4)
    return [poly(t,2),A,B,S,W]
def test(n,grid,values,cc,aa,include):
    H=R(1)/n
    alpha=1-4*H
    a=R(aa)
    u=R(cc)
    assert u*(2-4*H-R('.2')-R('.01275')*4+(1-u)/R('1.1'))/R('1.1')>a
    assert u/2*(1-u/2-R('.2'))>a/(2*H*(1/(2*H)).sinh())**2
    v=[R(0)]*5
    mins=[R(100)]*5
    for j in range(grid):
        t,y=R(j)/grid,R(j+1)/grid
        if j:b=(-t).exp()*((y**alpha-t**alpha)/alpha if n>4 else (y/t).log())
        for i in range(5):
            if j:v[i]+=values[j+1][i]*b
            else:v[i]=y**(3+alpha)/(3*(3+alpha))
            if 10*j>=grid:
                D=y.exp()*v[i]/t**alpha
                c=t+values[j][i]/D
                s=t/(2*H)
                diff=u*(c-2+(1-u)/(1+y))/(1+y)-a*(s/s.sinh())**2
                mins[i]=min(mins[i],diff.lower())
    print(n,cc,aa,[v.str(8) for v in mins[:include]])
    assert all(x>0 for x in mins[:include])
if __name__=='__main__':
    grid=4000
    values=[partial(R(k)/grid) for k in range(grid+1)]
    for n,cc,aa,k in [(4,'.75','.40',4),(8,'.75','.29',5),(9,'.75','.59',4),(12,'1','1.20',5),(24,'1','1.36',5)]:
        test(n,grid,values,cc,aa,k)


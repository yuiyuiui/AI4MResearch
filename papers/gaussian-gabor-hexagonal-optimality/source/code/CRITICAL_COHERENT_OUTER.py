"""Explicit near-critical comparison outside a stated deformation disk."""

from fractions import Fraction as F
from functools import lru_cache
import argparse
import json
import math
import time

import CUBIC_HESSIAN_BRIDGE as cubic
import HESSIAN_BRIDGE_CERTIFICATE as bridge
import HESSIAN_REAL_CELL_CERTIFICATE as pilot
import LOWER_REAL_MIDDLE_CERTIFICATE as lower
from MID_FIBER_INTERVAL import Interval, ONE, ZERO, PI, SCALE, cis, exp_interval


KEYS=bridge.PAIR_KEYS
Y=bridge.base.HEXY
R_SQUARED=F(1,10)


def up(x):
    return F(x.hi,SCALE)


def down(x):
    return F(x.lo,SCALE)


def exponential_upper(t):
    return F(bridge.exponential_point(t.lo).hi,SCALE)


def exponential_lower(t):
    return F(bridge.exponential_point(t.hi).lo,SCALE)


def rational_sqrt_below(q,scale=10**10):
    return F(math.isqrt(q.numerator*scale**2//q.denominator),scale)


@lru_cache(maxsize=1)
def hex_symbol_constants():
    by_degree=[ZERO,ZERO,ZERO]
    peak=ONE
    for (m,n) in KEYS:
        j=m*m+m*n+n*n
        q=Interval.point(j)/Y
        w=exp_interval(-PI*q/2)
        alternating=(-1)**((m+n+m*n)%2)
        by_degree[0]+=2*alternating*w*q
        by_degree[1]+=2*alternating*w*q.square()
        by_degree[2]+=2*w*q.square()*q
        peak+=2*(-1)**((m*n)%2)*w*cis(F(n-m,6)%1)[0]
    q=exponential_upper(PI/(2*Y))
    moment_tails=[16*27**(i+1)*q**27/(1-2*q)*up((ONE/Y) if i==1 else
        ((ONE/Y).square() if i==2 else (ONE/Y).square()/Y)) for i in (1,2,3)]
    v=[x+Interval.hull(-t,t) for x,t in zip(by_degree,moment_tails)]
    linear=-PI.square()*v[0]
    quadratic=PI.square().square()*v[1]/4
    sixth=(2*PI).square().square()*(2*PI).square()*F(11,32*math.factorial(6))*v[2]
    outside_weight=exponential_lower(PI*Y)
    t=exponential_upper(2*PI*Y)
    root_t=exponential_upper(PI*Y)
    product=(1-t/(1-t))**2*(1-root_t/(1-t))**4
    outside=16*rational_sqrt_below(2*down(Y))*down(Y)*R_SQUARED*outside_weight*product
    peak_bound=up(peak)+16*27*q**27/(1-2*q)
    assert linear.lo>0 and quadratic.hi<0
    assert down(linear)+2*down(quadratic)*R_SQUARED-3*up(sixth)*R_SQUARED**2>0
    return down(linear),up(linear),down(quadratic),up(sixth),outside,peak_bound


def critical_reference(epsilon_hi):
    a,ahi,c,sixth,outside,peak=hex_symbol_constants()
    assert outside>ahi*epsilon_hi/down(PI)
    cut=exponential_upper(PI*R_SQUARED/epsilon_hi)
    a_scaled=a/up(PI)+2*c*epsilon_hi/down(PI)**2-6*sixth*epsilon_hi**2/down(PI)**3
    a_scaled-=a*R_SQUARED*cut/(epsilon_hi*(1-cut))
    assert a_scaled>0
    return a_scaled,peak


def phi_point(value):
    if value==0:
        return ONE
    z=Interval(value,value)
    if value<SCALE//16:
        p=ONE-z/2+z.square()/6
        return Interval((p-z.square()*z/24).lo,p.hi)
    return (ONE-bridge.exponential_point(value))/z


def expm1_weight(t,eps):
    w=Interval(bridge.exponential_point(t.hi).lo,bridge.exponential_point(t.lo).hi)
    arg=2*eps*t
    phi=Interval(phi_point(arg.hi).lo,phi_point(arg.lo).hi)
    return -2*t*w*phi


def cosine_sine(m,n,x,xmid):
    c,s=cis((F(-m,6)+n*xmid/3)%1)
    dx=max(abs(F(x.lo,SCALE)-xmid),abs(F(x.hi,SCALE)-xmid))
    wiggle=up(2*PI*abs(n)*dx/3)
    cap=Interval.point(wiggle).hi
    return tuple(Interval(max(-SCALE,v.lo-cap),min(SCALE,v.hi+cap)) for v in (c,s))


def shape_value(x,y,xmid,eps,a,b,with_gradient):
    metric=lower.metric_box(x,y)
    upper_value=Interval.point(a)
    grad_x=grad_y=ZERO
    s=ONE+2*eps
    for m,n in KEYS:
        t=PI*metric[m,n]/2
        st=s*t
        w=Interval(bridge.exponential_point(st.hi).lo,bridge.exponential_point(st.lo).hi)
        c,si=cosine_sine(m,n,x,xmid)
        psign=2*(-1)**((m*n)%2)
        nsign=2*(-1)**((m+n+m*n)%2)
        at=expm1_weight(t,eps)
        upper_value+=psign*a*w*c-nsign*b*at
        if with_gradient:
            g=(m+x*n)/y
            xt=PI*n*g
            yt=(PI/2)*(n*n-g.square())
            d1=-psign*a*s*w*c + nsign*b*(at+2*w)
            grad_x+=d1*xt-psign*a*w*si*(2*PI*n/3)
            grad_y+=d1*yt
    return upper_value,grad_x,grad_y


def candidate_tails(height,a,b):
    z=bridge.LEAST_HEIGHT
    assert max(z+F(5,4)/z,height+F(5,4)/height)<F(5,2)
    q=exponential_upper(PI/4)
    ((s0,t0),(s2,t2),_)=cubic.gaussian_one_d(q)
    return 2*a*s0*t0+4*b*up(PI)*(t2*s0+t0*s2)


def scaled_cusp(eps_hi,height):
    u=1+2*eps_hi
    pi_y=PI*height
    assert 3*u<down(pi_y) and u<F(3,2)
    q=exponential_upper(pi_y/(2*u))
    y_factor=cubic.sqrt_over(2*height)
    py=up(pi_y)
    residual=F(0)
    for n in range(-5,6):
        for l in range(-5,6):
            if (n+l)%2!=1 or (n==0 and abs(l)==1) or (abs(n)==1 and l==0):
                continue
            c=exponential_upper(pi_y*(F(n*n,2)+F(l*l,2*u)))
            residual+=c*(F(1,2)+py*F(n*n+l*l,2))
    ((s0,t0),(s2,t2),_)=cubic.gaussian_one_d(q)
    residual+=t0*s0+py*(t2*s0+t0*s2)
    slope=y_factor*(4*py*q+2*residual)
    return (1+2*exponential_lower(PI*(1+eps_hi)/(2*height)))/slope


def cover(eps_lo,eps_hi,radius,height,a,b,external_cusp=False):
    t=exp_interval(Interval.point(radius))
    cosh=(t+ONE/t)/2
    if not external_cusp:
        assert scaled_cusp(eps_hi,height)>b/a
    err=candidate_tails(height,a,b)
    ep=Interval.hull(eps_lo,eps_hi)
    stack=[(F(0),F(1,2),bridge.LEAST_HEIGHT,height,0)]
    counts=dict(local=0,reduced_excluded=0,coherent=0,split=0)
    best=math.inf
    while stack:
        x0,x1,y0,y1,depth=stack.pop()
        if x1*x1+y1*y1<1:
            counts["reduced_excluded"]+=1
            continue
        xc,yc=(x0+x1)/2,(y0+y1)/2
        x,y=Interval.hull(x0,x1),Interval.hull(y0,y1)
        if bridge.local_contains(x,y,cosh):
            counts["local"]+=1
            continue
        r,gx,gy=shape_value(x,y,xc,ep,a,b,True)
        low=down(r)-err
        if low<=0:
            val=shape_value(Interval.point(xc),Interval.point(yc),xc,ep,a,b,False)[0]
            low=down(val)-pilot.max_abs(gx)*(x1-x0)/2-pilot.max_abs(gy)*(y1-y0)/2-err
        if low>0:
            counts["coherent"]+=1
            best=min(best,low)
            continue
        if depth>=23 or counts["split"]>=6000:
            raise ArithmeticError(f"Coherent witnesses unresolved on {(x0,x1,y0,y1)}: {float(low)}")
        counts["split"]+=1
        if x1-x0>y1-y0:
            stack.extend(((x0,xc,y0,y1,depth+1),(xc,x1,y0,y1,depth+1)))
        else:
            stack.extend(((x0,x1,y0,yc,depth+1),(x0,x1,yc,y1,depth+1)))
    assert counts["coherent"]>0 and sum(counts.values())==2*counts["split"]+1
    return counts,best


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("epsilon_hi",type=F)
    p.add_argument("radius",type=F)
    p.add_argument("--height",type=F,default=F(3,2))
    p.add_argument("--pieces",type=int,default=1)
    o=p.parse_args()
    assert 0<o.epsilon_hi<=F(1,30) and 0<o.radius<F(1,2) and 1<=o.pieces<=512
    begin=time.monotonic()
    for i in range(o.pieces):
        lo,hi=(o.epsilon_hi*j/o.pieces for j in (i,i+1))
        a,b=critical_reference(hi)
        cnt,margin=cover(lo,hi,o.radius,o.height,a,b)
        print(json.dumps(dict(status="VERIFIED_OUTSIDE_LOCAL_RADIUS",epsilon_lo=str(lo),epsilon_hi=str(hi),
            a_over_epsilon_floor=bridge.decimal_floor(a),b_reference_ceiling=str(F(math.ceil(b*10**12),10**12)),
            local_radius=str(o.radius),shape_tree=cnt,margin_floor=bridge.decimal_floor(margin),
            elapsed_seconds=time.monotonic()-begin)),flush=True)


if __name__=="__main__":
    main()

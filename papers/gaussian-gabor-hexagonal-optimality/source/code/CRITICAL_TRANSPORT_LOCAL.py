"""Explicit small-density/small-deformation transport comparison."""

from fractions import Fraction as F
from functools import lru_cache
import argparse
import json
import math
import time

import CRITICAL_COHERENT_OUTER as critical
import CUBIC_HESSIAN_BRIDGE as cubic
import HESSIAN_BRIDGE_CERTIFICATE as bridge
import HESSIAN_REAL_CELL_CERTIFICATE as pilot
import TRANSPORT_BRIDGE_CERTIFICATE as transport
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, cis, exp_interval


KEYS=tuple((m,n) for m in range(6) for n in range(-5,6)
           if (m>0 or n>0) and m*m+m*n+n*n<27)
HEX_A=PI/(2*bridge.base.HEXY)
SQ_PI=bridge.SQ_PI


def length(k):
    m,n=k
    return m*m+m*n+n*n


def parity(k):
    m,n=k
    return (-1)**((m+n+m*n)%2)


def weight(k):
    return exp_interval(-HEX_A*length(k))


def safe_tail(z,power):
    assert 0<z<F(1,4)
    assert F(28,27)**(power+1)<2
    return 16*27**(power+1)*z**27/(1-2*z)


@lru_cache(maxsize=1)
def reference():
    peak=ONE
    first=second=F(0)
    z=critical.up(exp_interval(-HEX_A))
    for m,n in KEYS:
        v=weight((m,n))
        x=HEX_A*length((m,n))
        peak+=2*parity((m,n))*v*cis(F(m-n,3)%1)[0]
        first+=2*critical.up(x*v)
        second+=2*critical.up(x.square()*v)
    peak_radius=safe_tail(z,0)
    return (critical.down(peak)-peak_radius,critical.up(peak)+peak_radius,
            2*(first+critical.up(HEX_A)*safe_tail(z,1)),
            second+critical.up(HEX_A.square())*safe_tail(z,2))


@lru_cache(maxsize=16)
def longer_transport_remainder(lo,hi,r):
    prior=transport.DEGREE
    transport.DEGREE=8
    try:
        center=transport.averaged_taylor(lo,hi,8)
        shift=transport.averaged_taylor(lo,hi,8,True)
        remainder=transport.higher_degree_bound(lo,hi,r)
        for j in range(4,9):
            options=(center[j],shift[j]) if j in (6,8) else (center[j],)
            remainder+=max(sum(pilot.max_abs(v) for v in option.values())
                           for option in options)*r**(j-2)
        return remainder
    finally:
        transport.DEGREE=prior


def well_derivative(cap,r):
    t=exp_interval(Interval.point(r))
    cosh=(t+ONE/t)/2
    min_det=1-2*(1+cap)*cap*(critical.up(cosh)-1)
    floor_s=critical.rational_sqrt_below(min_det)
    assert 0<floor_s<=1
    low=critical.down(HEX_A*(ONE/t-cap))
    high=critical.up(HEX_A*(1+cap)*t/floor_s)
    assert high>low>1
    q=critical.exponential_upper(Interval.point(low))
    positive=sum(6*j*high*critical.exponential_lower(Interval.point(j*high)) for j in (1,3))
    negative=low/floor_s*(24*q**4+84*q**7+16*81*q**9/(1-2*q))
    return positive-negative


def lower_coefficients(eps,r,sigma,comparison):
    d=Interval.hull(1,1+eps)
    assert 1-(1+eps)*(critical.up(exp_interval(Interval.point(cubic.TAYLOR_DISK)))-1)>0
    tail=r**(cubic.DEGREE-1)/cubic.TAYLOR_DISK**(cubic.DEGREE+1)/(1-r/cubic.TAYLOR_DISK)
    group={}
    coeff={}
    for k in KEYS:
        j=length(k)
        if j not in group:
            w=weight(k)
            x=HEX_A*d*j
            h=(x.square()-2*x)/4
            third=-x.square()*x/24
            remainder=critical.up(w)*(
                sum(cubic.mean_fourier_norm(poly)*r**(n-2)
                    for n,poly in enumerate(cubic.taylor_polynomials(x)[4:],4))
                )+tail
            group[j]=(w,h,third,remainder)
        w,h,third,remainder=group[j]
        p=w*(h+sigma*third*cubic.cos_six(*k))
        coeff[k]=2*(critical.up(-parity(k)*p+comparison*parity(k)*w)+remainder)
    exp_r=exp_interval(Interval.point(r))
    u=HEX_A*((1+eps)*(ONE/exp_r)-eps)
    z=critical.exponential_upper(u)
    a=critical.up(HEX_A*(1+eps)*exp_r)
    major=(a*a+a)/2+comparison
    assert major>0
    return coeff,major*safe_tail(z,2),2*SQ_PI*major*critical.up(ONE/bridge.base.HEXY)*safe_tail(z,3)


def square_radius(x,y):
    return (x.square()-x*y+y.square())/bridge.base.HEXY


def cosine_intervals(k,xc,yc,radius_x,radius_y):
    m,n=k
    cos,sin=cis((m*xc+n*yc)%1)
    err=2*PI*(abs(m)*radius_x+abs(n)*radius_y)
    wiggle=err.hi
    return (
        cos,sin,
        Interval(max(-SCALE,cos.lo-wiggle),min(SCALE,cos.hi+wiggle)),
        Interval(max(-SCALE,sin.lo-wiggle),min(SCALE,sin.hi+wiggle)),
    )


def validate_polynomial(coeff,threshold,tail,one_minus_cos=False,well_radius=F(0)):
    stack=[(F(-1,2),F(1,2),F(-1,2),F(1,2),0)]
    leaves=splits=well=0
    min_margin=math.inf
    while stack:
        x0,x1,y0,y1,depth=stack.pop()
        if well_radius and critical.up(square_radius(Interval.hull(x0,x1),Interval.hull(y0,y1)))<=well_radius:
            well+=1
            continue
        xc,yc=(x0+x1)/2,(y0+y1)/2
        rx,ry=(x1-x0)/2,(y1-y0)/2
        direct=center=gx=gy=Interval.point(0)
        for k,c in coeff.items():
            m,n=k
            cc,_,cs,sn=cosine_intervals(k,xc,yc,rx,ry)
            if one_minus_cos:
                direct+=c*(ONE-cs)
                center+=c*(ONE-cc)
            else:
                direct+=c*cs
                center+=c*cc
            gx+=m*c*sn
            gy+=n*c*sn
        cap=min(critical.up(direct),critical.up(center)+2*critical.up(PI)*(
            pilot.max_abs(gx)*rx+pilot.max_abs(gy)*ry))
        margin=threshold-tail-cap
        if margin>0:
            leaves+=1
            min_margin=min(min_margin,margin)
            continue
        if depth>=22 or splits>=12000:
            raise ArithmeticError(f"Phase polynomial unresolved on {(x0,x1,y0,y1)}, margin={float(margin)}")
        splits+=1
        if x1-x0>y1-y0:
            stack.extend(((x0,xc,y0,y1,depth+1),(xc,x1,y0,y1,depth+1)))
        else:
            stack.extend(((x0,x1,y0,yc,depth+1),(x0,x1,yc,y1,depth+1)))
    assert leaves+well==splits+1
    return dict(leaves=leaves,splits=splits,local_well=well,min_margin=bridge.decimal_floor(min_margin))


def lower_comparison(eps,r,comparison):
    trees=[]
    for sigma in (-r,r):
        coeff,tail,well_tail=lower_coefficients(eps,r,sigma,comparison)
        raw_leading=sum(c*critical.up(Interval.point(length(k))/bridge.base.HEXY) if c>=0
                    else c*critical.down(Interval.point(length(k))/bridge.base.HEXY)
                    for k,c in coeff.items())
        leading=raw_leading*(SQ_PI if raw_leading>=0 else critical.down(PI.square()))+well_tail
        assert leading<0, float(leading)
        quartic=(2*critical.up(PI))**4/24*sum(abs(c)*
                    critical.up((Interval.point(length(k))/bridge.base.HEXY).square()) for k,c in coeff.items())
        local=min(F(1,100),-leading/(2*quartic))
        trees.append(validate_polynomial(coeff,F(0),2*tail,True,local))
    derivative=well_derivative(eps,r)
    assert derivative>0
    ref=reference()
    return derivative/(2*ref[2])-comparison,trees


def upper_comparison(eps,r,gain,target):
    blo,bhi,_,second_moment=reference()
    bmin=blo*(1-eps)-2*eps**2*second_moment
    assert bmin>0
    e=longer_transport_remainder(F(1),1+eps,r)
    delta=target-gain
    needed=delta*(bhi if delta>=0 else bmin)
    threshold=transport.PENALTY*bmin-e-needed
    _,_,second,third=transport.averaged_taylor(F(1),1+eps,3)
    tail=transport.PENALTY*safe_tail(critical.up(exp_interval(-HEX_A)),0)
    trees=[]
    for sigma in (-r,r):
        coeff={}
        for m,n in ((m,n) for m in range(9) for n in range(-8,9) if m>0 or n>0):
            k=m,n
            j=length(k)
            factor=exp_interval(HEX_A*Interval.hull(0,eps)*j)
            other=second.get(k,Interval.point(0))+sigma*third.get(k,Interval.point(0))
            lattice=transport.PENALTY*weight(k) if k in KEYS else Interval.point(0)
            coeff[k]=2*parity(k)*(lattice-factor*other)
        trees.append(validate_polynomial(coeff,threshold-transport.PENALTY,tail))
    return bmin,threshold,e,trees


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("epsilon",type=F)
    p.add_argument("radius",type=F)
    p.add_argument("--lower-envelope",type=F,default=F(3,10))
    o=p.parse_args()
    assert 0<o.epsilon<=F(1,30) and 0<o.radius<=F(1,5)
    begin=time.monotonic()
    gain,trees=lower_comparison(o.epsilon,o.radius,o.lower_envelope)
    print(json.dumps(dict(status="LOWER_COMPARISON_VERIFIED",relative_floor=bridge.decimal_floor(gain),
                         phase_trees=trees,elapsed_seconds=time.monotonic()-begin)),flush=True)
    target=F(1,1000)
    bmin,mmax,e,tops=upper_comparison(o.epsilon,o.radius,gain,target)
    print(json.dumps(dict(status="VERIFIED_LOCAL_STRIP",epsilon_hi=str(o.epsilon),local_radius=str(o.radius),
       relative_ratio_gain_floor=str(target),upper_defect=float(e),b_hex_floor=float(bmin),
       modified_top_ceiling=float(mmax),phase_trees=tops,elapsed_seconds=time.monotonic()-begin)),flush=True)


if __name__=="__main__":
    main()

"""Real-density all-shape certificate below 3/2 using one-sided shells."""

from fractions import Fraction as F
import json
import math
import sys
import time

import LOWER_REAL_MIDDLE_CERTIFICATE as lower
import REAL_MIDDLE_CERTIFICATE as base
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, cis, exp_interval
from SHELL_ENDPOINT_CERTIFICATE import exp_bounds


def cosine_range(dlo,dhi):
    endpoints=(cis(dlo/2)[0],cis(dhi/2)[0])
    lo=min(c.lo for c in endpoints)
    hi=max(c.hi for c in endpoints)
    for j in range(math.ceil(dlo),math.floor(dhi)+1):
        lo=min(lo,(-1)**j*SCALE)
        hi=max(hi,(-1)**j*SCALE)
    return F(lo,SCALE),F(hi,SCALE)


def shell_constants(start,end):
    action=(PI*start/(2*base.HEXY)).lo
    a=F(action*10**4//SCALE,10**4)
    assert F(12,5)<a<F(11,4)
    w=exp_bounds(-a)[1]
    red=max(F(0),-cosine_range(end,end)[1])
    blue=-cosine_range(start,start)[0]
    assert red<=blue<=F(1,2)+F(1,10**21)
    blue=min(blue,F(1,2))
    alpha=2*float(red)**2+2*math.sqrt((1-float(red)**2)**2+1+float(red))
    beta=2*float(blue)**2+2*math.sqrt((1-float(blue)**2)**2+1-float(blue))
    l,r=F(math.floor(alpha*1000)-1,1000),F(math.floor(beta*1000)-1,1000)
    assert 2<l<4 and 2<r<3
    assert 2-l*l/4+red+(l-2)*red**2>0
    assert 2-r*r/4-blue+(r-2)*blue**2>0
    tail=6*(w**2+w**3)+12*w**6+144*w**8/(1-w)**2
    penalty_inc,penalty_dec={},{}
    for j in (3,4):
        c0,c1=cosine_range(j*start,j*end)
        penalty_inc[j]=min(F(6),9/(2-c1))
        penalty_dec[j]=min(F(6),9/(2+c0))
    return a,w,l-2*tail,r-2*tail,penalty_inc,penalty_dec


def admissible_radius(a,d,la,lb,inc,dec):
    tlo,thi=exp_bounds(d)
    qm=1/thi
    if not (d<=F(3,10) and thi<F(3,2) and 3*a*qm>=6):
        return False
    assert 1+a*a/4-3*a*F(433,500)<0
    x=3*a*qm-a
    assert x>2 and 6>(x-1)/(x-2)
    x=2*a
    assert 3*a/4>(x-1)/(x-2)
    qp=(3*tlo+qm)/4
    qs=(thi+3/tlo)/4
    gain=(exp_bounds(a*(1-thi))[0]+2*exp_bounds(a*(1-qs))[0]-3)/3
    if gain<=0:
        return False
    e={}
    for j in (3,4,7):
        e[j]=(
            exp_bounds(a*(1-j*qm))[1]+2*exp_bounds(a*(1-j*qp))[1]
            -3*exp_bounds(-a*(j-1))[0]
        )/3
    z=exp_bounds(-a*qm)[1]
    remainder=12*e[7]+exp_bounds(a)[1]*144*z**9/(1-z)**2
    risk_a=sum(inc[j]*e[j] for j in inc)+remainder
    risk_b=sum(dec[j]*e[j] for j in dec)+remainder
    return risk_a<la*gain and risk_b<lb*gain


def local_radius(start,end):
    a,w,la,lb,inc,dec=shell_constants(start,end)
    assert la>0 and lb>0
    for n in range(55,0,-1):
        d=F(n,200)
        if admissible_radius(a,d,la,lb,inc,dec):
            return a,w,d
    raise ArithmeticError("No certified local radius")


def check_moments(w,ycut):
    assert F(5,4)/F(433,500)+F(433,500)<F(5,2)
    assert F(5,4)/ycut+ycut<F(5,2)
    assert F(314159,100000)/3>F(26,25)
    s0,s2,s4=(
        (1 if p==0 else 0)
        + 2*sum(n**p*exp_bounds(-F(26,25)*n*n)[1] for n in range(1,5))
        + 4*5**p*exp_bounds(-F(26,25)*25)[1] for p in (0,2,4)
    )
    assert s0*s2<F(3,2)
    assert 2*s0*s4+2*s2*s2<F(15,2)
    jsum=6*w+18*w**3+24*w**4+84*w**7+16*81*w**9/(1-2*w)
    assert F(2,3)*jsum<F(2,5)
    j2sum=6*w+54*w**3+96*w**4+588*w**7+16*729*w**9/(1-2*w)
    assert F(22,7)**2*j2sum/3<10


def configure(start,end,step,lr,li,g,ycut):
    assert F(4,3)<=start<end<=F(3,2) and F(1)<ycut<=F(13,10)
    assert exp_interval(-PI*start/(2*ycut)).hi<SCALE//2
    action,w,d=local_radius(start,end)
    check_moments(w,ycut)
    base.REFERENCE_L,base.INNER_L,base.GRID,base.YMAX=lr,li,g,ycut
    radius=exp_interval(Interval.point(d))
    cosh=(radius+ONE/radius)/2

    def local_box(x,y):
        u=(F(1,2)-x).square()
        for endpoint in (y.lo,y.hi):
            h=Interval(endpoint,endpoint)
            if ((h+(F(3,4)+u)/h)/(2*base.HEXY)).hi>cosh.lo:
                return False
        return True

    trial_bounds=base.trial_bounds
    extra=F(24*li*li+45,8)*step**2

    def enlarged_trials(dlo,dhi,x,y):
        a,b=trial_bounds(dlo,dhi,x,y)
        return a+extra,b-extra

    base.local_box=local_box
    base.weights=lower.weights
    base.contraction=lower.contraction
    base.trial_bounds=enlarged_trials
    return action,d


def main():
    start,end,step,ycut=map(F,sys.argv[1:5])
    lr,li,g,lo,hi=map(int,sys.argv[5:])
    assert 0<=lo<hi and start+step*hi<=end
    action,d=configure(start,end,step,lr,li,g,ycut)
    elapsed=time.monotonic()
    bounds=lower.reference_at(start+step*lo)
    for i in range(lo,hi):
        dlo,dhi=start+step*i,start+step*(i+1)
        next_bounds=lower.reference_at(dhi)
        error=F(1,2*lr**2)+F(2,g**2)+base.TAIL+F(16*lr**2+10,8)*step**2
        a_ref=min(bounds[0],next_bounds[0])-error
        b_ref=max(bounds[1],next_bounds[1])+error
        assert 0<a_ref<b_ref<3*a_ref
        count,margin=base.cover(dlo,dhi,a_ref,b_ref)
        print(json.dumps(dict(
            status="VERIFIED_CELL",i=i,density_lo=str(dlo),density_hi=str(dhi),
            a_reference_floor=str(a_ref),b_reference_ceiling=str(b_ref),
            action_floor=str(action),local_radius=str(d),shape_tree=count,minimum_margin=margin,
            elapsed_seconds=time.monotonic()-elapsed,
        )),flush=True)
        bounds=next_bounds


if __name__=="__main__":
    main()

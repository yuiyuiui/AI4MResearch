"""Continuous small-deformation and all-phase finite-cell sign certificates."""

from fractions import Fraction as F
from math import floor, isqrt
import json
import sys
import time

import LOWER_REAL_MIDDLE_CERTIFICATE as lower
import REAL_MIDDLE_CERTIFICATE as base
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, exp_interval
from SUBHALF_CERTIFICATE import cosine_range


def sqrt_lower(x):
    x=F(x)
    precision=10**12
    return F(isqrt((x.numerator*precision**2)//x.denominator),precision)


def exp_bounds(x):
    value=exp_interval(Interval.point(x))
    return F(value.lo,SCALE),F(value.hi,SCALE)


def action_range(start,end):
    a=(PI*start/(2*base.HEXY)).lo
    b=(PI*end/(2*base.HEXY)).hi
    return F(a*10**4//SCALE,10**4),F(-(-b*10**4//SCALE),10**4)


def edge_constants(start,end):
    a0,a1=action_range(start,end)
    assert F(9,4)<=a0<=a1<=F(11,4)
    w0,w1=exp_bounds(-a1)[0],exp_bounds(-a0)[1]
    c0=max(F(0),-cosine_range(end,end)[1])
    c1=-cosine_range(start,start)[0]
    assert c0<=c1<=F(71,100)
    left=2*c0*c0+2*sqrt_lower((1-c0*c0)**2+1+c0)
    right=2*c1*c1+2*sqrt_lower((1-c1*c1)**2+1-c1)
    l,r=F(floor(left*1000)-1,1000),F(floor(right*1000)-1,1000)
    assert 2<l<4 and 2<r<3 and 2*(r-2)*c1<1
    assert 2-l*l/4+c0+(l-2)*c0*c0>0
    assert 2-r*r/4-c1+(r-2)*c1*c1>0
    tail=6*(w1**2+w1**3)+12*w1**6+144*w1**8/(1-w1)**2
    la,lb=l-2*tail,r-2*tail
    assert la>2 and lb>2
    gap_a,gap_b=min(F(6),9/(2-c1)),min(F(6),9/(2+c0))
    a_lo,a_hi=1-w1*(gap_a+tail),1-w0*(l-tail)
    b_lo,b_hi=1+w0*(r-tail),1+w1*(gap_b+tail)
    assert 0<a_lo<a_hi<1<b_lo<b_hi
    inc,dec={},{}
    for j in (3,4,7):
        low,high=cosine_range(j*start,j*end)
        inc[j]=min(F(6),9/(2-high))
        dec[j]=min(F(6),9/(2+low))
    qa=max(F(0),2*la*la/3-2*c1*(la+dec[3]))
    qb=max(F(0),2*lb*lb/3+2*c1*min(F(0),lb-dec[3]))
    return a0,a1,w0,w1,la,lb,a_lo,a_hi,b_lo,b_hi,inc,dec,qa,qb


def radius_margin(constants,d):
    a0,a1,w0,w1,la,lb,a_lo,a_hi,b_lo,b_hi,inc,dec,qa,qb=constants
    tlo,thi=exp_bounds(d)
    qm=1/thi
    if not (d<=F(3,10) and thi<F(3,2) and 3*a0*qm>=6):
        return None
    assert 1+a0*a0/4-3*a0*F(433,500)<0
    x=3*a0*qm-a0
    assert x>2 and 6>(x-1)/(x-2)
    x=2*a0
    assert 3*a0/4>(x-1)/(x-2)
    qp=(3*tlo+qm)/4
    qs=(thi+3/tlo)/4
    gain=(exp_bounds(a0*(1-thi))[0]+2*exp_bounds(a0*(1-qs))[0]-3)/3
    if gain<=0:
        return None
    e={}
    for j in (3,4,7):
        e[j]=(
            exp_bounds(a0*(1-j*qm))[1]+2*exp_bounds(a0*(1-j*qp))[1]
            -3*exp_bounds(-a0*(j-1))[0]
        )/3
    z=exp_bounds(-a0*qm)[1]
    later=exp_bounds(a0)[1]*144*z**9/(1-z)**2
    risk_a=inc[3]*e[3]+inc[4]*e[4]+2*inc[7]*e[7]+later
    risk_b=dec[3]*e[3]+dec[4]*e[4]+2*dec[7]*e[7]+later
    ca=(la*gain-risk_a)/d**2
    cb=(lb*gain-risk_b)/d**2
    mean_a=ca*w0/a_hi if ca>=0 else ca*w1/a_lo
    mean_b=cb*w0/b_hi if cb>=0 else cb*w1/b_lo
    cosh_hi=(thi+1/tlo)/2
    sinh_hi=(thi-1/thi)/2
    first=sqrt_lower(3)*a0*w0*exp_bounds(-a1*(cosh_hi-1+sinh_hi/4))[0]/2
    moment=18*z**3+24*z**4+84*z**7+1296*z**9/(1-2*z)
    rest=a1*sinh_hi*moment/(d*sqrt_lower(2))
    var_a=max(F(0),first*sqrt_lower(qa)-rest)**2
    var_b=max(F(0),first*sqrt_lower(qb)-rest)**2
    norm=1+6*(z+z**3+z**4)+12*z**7+144*z**9/(1-z)**2
    return mean_a+mean_b+(var_a+var_b)/((b_hi-a_lo)*norm)


def choose_radius(start,end):
    constants=edge_constants(start,end)
    for i in range(50,0,-1):
        d=F(i,200)
        margin=radius_margin(constants,d)
        if margin is not None and margin>0:
            return constants[0],constants[3],d,margin
    raise ArithmeticError("The rotational variance test has no positive local radius")


def check_moments(w,ycut):
    assert F(5,4)/F(433,500)+F(433,500)<F(5,2)
    assert F(5,4)/ycut+ycut<F(5,2)
    assert F(314159,100000)*base.START/4>=F(49,50)
    c=F(49,50)
    s0,s2,s4=(
        (1 if p==0 else 0)
        + 2*sum(n**p*exp_bounds(-c*n*n)[1] for n in range(1,5))
        + 4*5**p*exp_bounds(-c*25)[1] for p in (0,2,4)
    )
    assert s0*s2<F(17,10)
    assert 2*s0*s4+2*s2*s2<F(15,2)
    jsum=6*w+18*w**3+24*w**4+84*w**7+16*81*w**9/(1-2*w)
    assert F(2,3)*jsum<F(9,20)
    j2sum=6*w+54*w**3+96*w**4+588*w**7+16*729*w**9/(1-2*w)
    assert F(22,7)**2*j2sum/3<10


def configure(start,end,step,lr,li,g,ycut):
    assert F(5,4)<=start<end<=F(3,2) and F(1)<ycut<=F(13,10)
    assert exp_interval(-PI*start/(2*ycut)).hi<SCALE//2
    action,w,d,local_margin=choose_radius(start,end)
    base.START,base.REFERENCE_L,base.INNER_L,base.GRID,base.YMAX=start,lr,li,g,ycut
    check_moments(w,ycut)
    radius=exp_interval(Interval.point(d))
    cosh=(radius+ONE/radius)/2

    def local_box(x,y):
        u=(F(1,2)-x).square()
        for endpoint in (y.lo,y.hi):
            h=Interval(endpoint,endpoint)
            if ((h+(F(3,4)+u)/h)/(2*base.HEXY)).hi>cosh.lo:
                return False
        return True

    fixed_trials=base.trial_bounds
    extra=F(32*li*li+45,8)*step**2

    def enlarged_trials(dlo,dhi,x,y):
        a,b=fixed_trials(dlo,dhi,x,y)
        return a+extra,b-extra

    base.local_box=local_box
    base.weights=lower.weights
    base.contraction=lower.contraction
    base.trial_bounds=enlarged_trials
    return action,d,float(local_margin)


def main():
    if sys.argv[1]=="--radius-only":
        start,end=map(F,sys.argv[2:])
        action,w,d,margin=choose_radius(start,end)
        print(json.dumps(dict(start=str(start),end=str(end),a0=str(action),
                              d0=str(d),margin_display=float(margin))))
        return
    start,end,step,ycut=map(F,sys.argv[1:5])
    lr,li,g,lo,hi=map(int,sys.argv[5:])
    assert 0<=lo<hi and start+step*hi<=end
    action,d,local_margin=configure(start,end,step,lr,li,g,ycut)
    elapsed=time.monotonic()
    bounds=lower.reference_at(start+step*lo)
    for i in range(lo,hi):
        dlo,dhi=start+step*i,start+step*(i+1)
        next_bounds=lower.reference_at(dhi)
        error=F(9,16*lr**2)+F(9,4*g**2)+base.TAIL+F(18*lr**2+10,8)*step**2
        a_ref=min(bounds[0],next_bounds[0])-error
        b_ref=max(bounds[1],next_bounds[1])+error
        assert 0<a_ref<b_ref<3*a_ref
        count,margin=base.cover(dlo,dhi,a_ref,b_ref)
        print(json.dumps(dict(
            status="VERIFIED_CELL",i=i,density_lo=str(dlo),density_hi=str(dhi),
            a_reference_floor=str(a_ref),b_reference_ceiling=str(b_ref),action_floor=str(action),
            local_radius=str(d),local_margin_display=local_margin,shape_tree=count,
            minimum_margin=margin,elapsed_seconds=time.monotonic()-elapsed,
        )),flush=True)
        bounds=next_bounds


if __name__=="__main__":
    main()

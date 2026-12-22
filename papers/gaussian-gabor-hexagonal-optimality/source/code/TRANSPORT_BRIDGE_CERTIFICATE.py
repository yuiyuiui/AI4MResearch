"""Certified upper-edge phase transport combined with the cubic bridge."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json
import math
import time

import numpy as np
from scipy.linalg import eig_banded

import BRIDGE_BANDED_INTERVAL as bands
import CUBIC_HESSIAN_BRIDGE as cubic
import HESSIAN_BRIDGE_CERTIFICATE as bridge
import HESSIAN_REAL_CELL_CERTIFICATE as pilot
import HESSIAN_SLICE_CERTIFICATE as slice_proof
from MID_FIBER_INTERVAL import Interval, ONE, ZERO, PI, SQRT3, SCALE, exp_interval


N=5
DEGREE=6
GENERATOR=F(2,25)
PENALTY=4
UPPER_L,UPPER_GRID,UPPER_N=36,64,8
FIRST=((1,0),(0,1),(1,-1),(-1,0),(0,-1),(-1,1))
CORE=tuple((m,n) for m in range(-N,N+1) for n in range(-N,N+1) if m or n)
MAJORANT_K=8*F(PI.hi,SCALE)*GENERATOR
TAIL_SHELL=27
SHAPES=(((ONE,ZERO),(Interval.point(F(-1,2)),SQRT3/2),(Interval.point(F(-1,2)),-SQRT3/2)),
        ((SQRT3/2,Interval.point(F(1,2))),(-SQRT3/2,Interval.point(F(1,2))),(ZERO,-ONE)))


def directions(k):
    m,n=k
    j=m*m+m*n+n*n
    x=2*m+n
    return j,F(x*x-3*n*n,4*j),SQRT3*F(x*n,2*j)


CORE_DIRECTIONS={k:directions(k) for k in CORE}
TAIL_COUNTS={}
for m,n in CORE:
    j,r=m*m+m*n+n*n,max(abs(m),abs(n),abs(m+n))
    TAIL_COUNTS[j,r]=TAIL_COUNTS.get((j,r),0)+1


def commutator_sine(epsilon,k):
    if k==0:
        return ZERO
    angle=PI*k*epsilon
    maximum=pilot.max_abs(angle)
    assert maximum<10
    angle2=-angle.square()
    term=result=ONE
    for i in range(1,25):
        term=term*angle2/((2*i)*(2*i+1))
        result=result+term
    error=maximum**50/math.factorial(51)/(1-maximum**2/F(52*53))
    box=Interval.hull(-error,error)
    return (2*(-1)**abs(k)*k*PI)*(result+box)


def commutator(coeffs,generator,sine):
    output=defaultdict(lambda: ZERO)
    for (u,v),h in generator.items():
        for (m,n),x in coeffs.items():
            det=u*n-v*m
            if not det:
                continue
            key=u+m,v+n
            output[key]=output[key]+h*x*sine[det]
    return output


@lru_cache(maxsize=16)
def averaged_taylor(lo,hi,degree,shift_angle=False):
    d=Interval.hull(lo,hi)
    epsilon=d-1
    action=PI*d/(2*bridge.base.HEXY)
    sine={k:commutator_sine(epsilon,k) for k in range(-2*(N+degree),2*(N+degree)+1)}
    output=[defaultdict(lambda: ZERO) for _ in range(degree+1)]
    for s,t in SHAPES[shift_angle]:
        initial=[{} for _ in range(degree+1)]
        generator={}
        for k,(j,u,v) in CORE_DIRECTIONS.items():
            if k in FIRST:
                generator[k]=GENERATOR*(s*v-t*u)
            coefficients=slice_proof.tape(degree,action*j,s*u+t*v)
            wt=exp_interval(-action*j)
            for i,coefficient in enumerate(coefficients):
                initial[i][k]=wt*coefficient
        for i,coeffs in enumerate(initial):
            changing=coeffs
            for extra in range(degree-i+1):
                factor=3*math.factorial(extra)
                target=output[i+extra]
                for k,coeff in changing.items():
                    target[k]=target[k]+coeff/factor
                if i+extra<degree:
                    changing=commutator(changing,generator,sine)
    return tuple(dict(row) for row in output)


def exponential_bell(x):
    a=[F(1)]
    for n in range(1,DEGREE+1):
        a.append(x*sum(a[n-j]/math.factorial(j-1) for j in range(1,n+1))/n)
    return a


def higher_degree_bound(lo,hi,radius):
    action=PI*Interval.hull(lo,hi)/(2*bridge.base.HEXY)
    a0,a1=F(action.lo,SCALE),F(action.hi,SCALE)
    slope=MAJORANT_K*radius
    assert slope<F(1,2)
    er=F(exp_interval(Interval.point(radius)).hi,SCALE)
    tail=F(0)
    for (j,r),count in TAIL_COUNTS.items():
        x=a1*j
        a=exponential_bell(x)
        poly=sum(radius**n*sum(a[n-k]*math.comb(r+k-1,k)*MAJORANT_K**k for k in range(n+1))
                 for n in range(DEGREE+1))
        full=F(exp_interval(Interval.point(x*(er-1))).hi,SCALE)/(1-slope)**r
        assert full>=poly
        tail+=count*F(exp_interval(Interval.point(-a0*j)).hi,SCALE)*(full-poly)
    root_over=cubic.sqrt_over(1/(1-slope))
    z=F(exp_interval(Interval.point(-a0/er)).hi,SCALE)*root_over
    assert 0<z<F(1,2)
    # r <= J/2 when J >= 27, so the same geometric tail controls all omitted modes.
    far=16*TAIL_SHELL*z**TAIL_SHELL/(1-2*z)
    return (tail+far)/radius**2


@lru_cache(maxsize=8)
def high_norms(lo,hi):
    at_zero=averaged_taylor(lo,hi,DEGREE)
    at_pi_six=averaged_taylor(lo,hi,DEGREE,True)
    norms=[]
    for k in range(4,DEGREE+1):
        choices=[at_zero[k],at_pi_six[k]] if k==6 else [at_zero[k]]
        norms.append(max(sum(pilot.max_abs(v) for v in table.values()) for table in choices))
    return tuple(norms)


def transport_remainder(lo,hi,d):
    return (sum(c*d**(k-2) for k,c in enumerate(high_norms(lo,hi),4))
            +higher_degree_bound(lo,hi,d))


def modified_coefficients(lo,hi,sigma):
    a=PI*Interval.hull(lo,hi)/(2*bridge.base.HEXY)
    _,_,second,third=averaged_taylor(lo,hi,3)
    keys=((m,n) for m in range(UPPER_N+1) for n in range(-UPPER_N,UPPER_N+1)
          if m>0 or n>0)
    output={}
    for k in keys:
        j=k[0]**2+k[0]*k[1]+k[1]**2
        w=PENALTY*exp_interval(-a*j)
        output[k]=w-second.get(k,ZERO)-sigma*third.get(k,ZERO)
    return output


def upper_dyadic(delta,coefficients):
    real,imag,quantization=bands.dyadic_bands(delta,UPPER_L,UPPER_GRID,coefficients,UPPER_N)
    values=(real+1j*imag)/bands.MATRIX_SCALE
    top=max(eig_banded(a,lower=True,eigvals_only=True,check_finite=False)[-1] for a in values)
    shift=F(math.ceil(top*bands.CHOLESKY_SCALE),bands.CHOLESKY_SCALE)+2*bands.RESIDUAL_PAD
    residual=bands.cholesky_residual(real,imag,shift,-1)
    assert residual+quantization<bands.RESIDUAL_PAD
    return shift+PENALTY-1


@lru_cache(maxsize=32)
def top_enclosures(lo,hi,radius):
    middle=(lo+hi)/2
    output=[]
    for s in (F(0),-radius,radius):
        at_middle=modified_coefficients(middle,middle,s)
        over_cell=modified_coefficients(lo,hi,s)
        bound=upper_dyadic(middle,at_middle)
        errs=2*sum(pilot.max_abs(c-at_middle[k]) for k,c in over_cell.items())
        m2=n2=n1=F(0)
        for (m,n),c in over_cell.items():
            maximum=2*pilot.max_abs(c)
            m2+=m*m*maximum
            n1+=abs(n)*maximum
            n2+=n*n*maximum
        phase_drift=F(PI.hi,SCALE)*UPPER_L*(hi-lo)*n1
        localisation=bridge.SQ_PI*m2/(8*UPPER_L**2)
        phase_grid=bridge.SQ_PI*n2/(2*UPPER_GRID**2)
        output.append(bound+errs+phase_drift+localisation+phase_grid+PENALTY*bridge.TAIL)
    return tuple(output)


def choose(cubic_profile,lo,hi,cap,alo,ahi,blo,bhi,bottom,top):
    l0,l1,l2=bottom[0],bottom[2],bottom[4]
    b0,b1,b2=top
    for j in range(math.floor(200*cap),3,-1):
        d=F(j,200)
        e0=cubic.remainder_bound(cubic_profile,d)
        e1=transport_remainder(lo,hi,d)
        weight=d/cap
        normalized=[]
        for ml,mh in ((l1,b1),(l2,b2)):
            low=(1-weight)*l0+weight*ml-ahi-e0
            high=PENALTY*blo-((1-weight)*b0+weight*mh)-e1
            normalized.append(low/(ahi if low>=0 else alo)+high/(bhi if high>=0 else blo))
        if min(normalized)>0:
            return d,min(normalized),e0,e1
    raise ArithmeticError(f"Transport local gain unresolved on {(lo,hi)}")


def main():
    o=bridge.arguments()
    assert F(1)<o.start and o.step>0 and 0<=o.first<o.last
    assert 5<=o.reference<=512 and 5<=o.witness<=220 and 2<=o.grid<=360
    assert 1<o.height<F(5,2) and 2<=o.witness_phases<=64
    assert F(1,50)<=o.radius_cap<=F(1,5)
    section=bridge.Section(o.reference,o.witness,o.grid,o.height,o.witness_phases)
    bridge.base.INNER_L=section.witness
    bridge.lower.phase_kernel=bands.phase_kernel
    start,end=o.start+o.step*o.first,o.start+o.step*o.last
    constants=cubic.moments(start,end,o.radius_cap)
    err=bridge.errors_for_witness(o.step,cubic.shape_moments(start,section.height),section)
    simple=bridge.cusp_ratio
    bridge.cusp_ratio=lambda d,y: max(simple(d,y),cubic.poissoned_cusp(d,y)) if y==section.height else simple(d,y)
    beginning=time.monotonic()
    edge=cubic.local_edges(start,section,o.radius_cap)
    for i in range(o.first,o.last):
        lo,hi=o.start+o.step*i,o.start+o.step*(i+1)
        new_edge=cubic.local_edges(hi,section,o.radius_cap)
        alo,bhi,*bottom=bridge.outer_edges(edge,new_edge,constants,o.step,section)
        ahi,blo=bridge.inner_reference(lo,hi,err,section)
        # Keep the upper transport envelope shared across groups of two cells.
        upl=o.start+o.step*max(o.first,i//2*2)
        upr=min(end,o.start+o.step*((i//2+1)*2))
        profile=cubic.remainder_profile(upl,upr)
        tops=top_enclosures(upl,upr,o.radius_cap)
        radius,gain,e0,e1=choose(profile,upl,upr,o.radius_cap,alo,ahi,blo,bhi,bottom,tops)
        local_floor=bridge.decimal_floor(gain)
        assert F(local_floor)>0
        count,margin,trials=bridge.shape_tree(lo,hi,alo,bhi,err,radius,section)
        tree_floor=bridge.decimal_floor(margin)
        assert F(tree_floor)>0
        print(json.dumps(dict(status="VERIFIED_CELL",i=i,density_lo=str(lo),density_hi=str(hi),
             local_radius=str(radius),local_margin_floor=local_floor,shape_margin_floor=tree_floor,
             upper_remainder_ceiling=str(F(math.ceil(e1*10**12),10**12)),
             lower_remainder_ceiling=str(F(math.ceil(e0*10**12),10**12)),
             shape_tree=count,new_rayleigh_trials=trials,elapsed_seconds=time.monotonic()-beginning)),
             flush=True)
        edge=new_edge


if __name__=="__main__":
    main()

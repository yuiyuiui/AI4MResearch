"""Dihedrally averaged cubic correction and real-density coverage."""

from fractions import Fraction as F
from functools import lru_cache
import json
import math
import time

import BRIDGE_BANDED_INTERVAL as bands
import HESSIAN_BRIDGE_CERTIFICATE as bridge
import HESSIAN_REAL_CELL_CERTIFICATE as pilot
import LOWER_REAL_MIDDLE_CERTIFICATE as lower
from MID_FIBER_INTERVAL import Interval, ONE, ZERO, PI, SCALE, exp_interval


DEGREE=14
TAYLOR_DISK=F(3,5)
FIRST_TAIL_SHELL=25
SHELLS={
    j:sum(m*m+m*n+n*n==j for m in range(-7,8) for n in range(-7,8))
    for j in range(1,FIRST_TAIL_SHELL)
}
assert F(3,4)*64>FIRST_TAIL_SHELL
assert exp_interval(Interval.point(TAYLOR_DISK)).hi<2*SCALE


def cos_six(m,n):
    x=2*m+n
    j=m*m+m*n+n*n
    return F(x**6-45*x**4*n**2+135*x*x*n**4-27*n**6,64*j**3)


COS6={k:cos_six(*k) for k in bridge.PAIR_KEYS}
assert all(abs(z)<=1 for z in COS6.values())


def cubic_polynomials(x):
    x2=x.square()
    x3=x*x2
    return x3/24,(3*x2-x3)/24,(6*x-6*x2+x3)/24


def moments(start,end,radius):
    s=PI*Interval.hull(start,end)/(2*bridge.base.HEXY)
    z=F(exp_interval(-s).hi,SCALE)
    assert F(s.hi,SCALE)<F(5,2) and z<F(1,4)
    assert 80*27**4*z**27/(1-2*z)<bridge.TAIL
    hf=hm=hd=df=dm=F(0)
    for j,count in SHELLS.items():
        if not count:
            continue
        x=s*j
        wx,p,p1,p2=pilot.polynomial_coefficients(x)
        extra=tuple(radius*pilot.max_abs(wx*c) for c in cubic_polynomials(x))
        w,q,q1,q2=map(pilot.max_abs,(wx,p,p1,p2))
        q,q1,q2=(u+v for u,v in zip((q,q1,q2),extra))
        hopp=F(2*j*count,3)
        mass=F(1,3)*bridge.SQ_PI*j*j*count
        hf+=hopp*w
        hm+=hopp*q
        hd+=hopp*(q+q1)
        df+=mass*w
        dm+=mass*(q1+q2)
    tail=8192*FIRST_TAIL_SHELL**6*z**FIRST_TAIL_SHELL/(1-2*z)
    return (hf+tail,hf+tail,df+tail),*((hm+tail,hd+tail,dm+tail),)*3


def local_edges(delta,section,radius):
    action=PI*delta/(2*bridge.base.HEXY)
    coeffs=[{} for _ in range(4)]
    for k in bridge.PAIR_KEYS:
        x=action*(k[0]*k[0]+k[0]*k[1]+k[1]*k[1])
        w,p,_,_=pilot.polynomial_coefficients(x)
        correction=radius*COS6[k]*w*x.square()*x/24
        for line,val in zip(coeffs,(w,p,p-correction,p+correction)):
            line[k]=val
    return tuple(bands.certified_reference(delta,section.reference,section.grid,weights)
                 for weights in coeffs)


def taylor_polynomials(action):
    polys=[[ONE]]
    deriv=[-action/math.factorial(k-1) for k in range(1,DEGREE+1)]
    for n in range(1,DEGREE+1):
        poly=[ZERO]*(n+1)
        for k in range(1,n+1):
            factor=deriv[k-1]/n
            shift=k%2
            for idx,coefficient in enumerate(polys[n-k]):
                poly[idx+shift]=poly[idx+shift]+factor*coefficient
        polys.append(poly)
    return polys


def mean_fourier_norm(polynomial):
    total=F(0)
    for h in range(0,len(polynomial),3):
        c=sum(F(math.comb(j,(j-h)//2),2**j)*polynomial[j]
              for j in range(h,len(polynomial),2))
        total+=(1 if h==0 else 2)*pilot.max_abs(c)
    return total


@lru_cache(maxsize=16)
def remainder_profile(start,end):
    action=PI*Interval.hull(start,end)/(2*bridge.base.HEXY)
    high=F(action.hi,SCALE)
    assert high<F(5,2)
    result=[F(0)]*(DEGREE+1)
    for j,n in SHELLS.items():
        if not n:
            continue
        x=action*j
        w=F(exp_interval(-x).hi,SCALE)
        for k,p in enumerate(taylor_polynomials(x)[4:],4):
            result[k]+=n*w*mean_fourier_norm(p)
    return action,tuple(result)


def remainder_bound(profile,radius):
    action,result=profile
    high=F(action.hi,SCALE)
    er=exp_interval(Interval.point(radius))
    erhi=F(er.hi,SCALE)
    assert erhi<F(5,4)
    assert ((high*erhi)**2+high*erhi)/2+(high**2+2*high)/4+radius*high**3/24<12
    circular=radius**(DEGREE-1)/TAYLOR_DISK**(DEGREE+1)/(1-radius/TAYLOR_DISK)
    polynomial=sum(result[k]*radius**(k-2) for k in range(4,DEGREE+1))
    z=F(exp_interval(-action/er).hi,SCALE)
    assert z<F(1,4)
    return (polynomial+sum(SHELLS.values())*circular
            +192*FIRST_TAIL_SHELL**4*z**FIRST_TAIL_SHELL/(1-2*z))


def choose_radius(prof,cap,alo,ahi,blo,bhi,modified):
    assert 0<alo<ahi<blo<bhi
    (m0lo,m0hi),(m1lo,m1hi),(m2lo,m2hi)=modified
    for j in range(math.floor(200*cap),3,-1):
        d=F(j,200)
        e=remainder_bound(prof,d)
        t=d/cap
        gains=[]
        for ml,mh in ((m1lo,m1hi),(m2lo,m2hi)):
            low=(1-t)*m0lo+t*ml-ahi-e
            high=blo-((1-t)*m0hi+t*mh)-e
            gains.append(low/(ahi if low>=0 else alo)+high/(bhi if high>=0 else blo))
        if min(gains)>0:
            return d,min(gains),e
    raise ArithmeticError("Dihedral cubic test has no certified radius in the requested range")


def gaussian_one_d(q):
    moments=[]
    for p in (0,2,4):
        assert q**13*F(7,6)**p<F(1,2)
        tail=4*6**p*q**36
        moments.append(((1 if p==0 else 0)+2*sum(j**p*q**(j*j) for j in range(1,6))+tail,tail))
    return moments


def shape_moments(start,height):
    z=bridge.LEAST_HEIGHT
    trace=max(z+F(5,4)/z,height+F(5,4)/height)
    eigen_floor=next(m for m in map(F,('1/2','9/20','2/5')) if trace<m+1/m)
    decay=PI*start*eigen_floor/2
    assert decay.lo>Interval.point(F(7,10)).hi
    q=F(bridge.exponential_point(decay.lo).hi,SCALE)
    ((s0,t0),(s2,_),(s4,_))=gaussian_one_d(q)
    assert 2*s0*t0<bridge.TAIL
    return s0*s2,(2*s0*s4+2*s2*s2)/(4*eigen_floor**2)


def sqrt_over(value,precision=10**10):
    value=F(value)
    return F(math.isqrt(value.numerator*precision**2//value.denominator)+1,precision)


def poissoned_cusp(delta,height):
    stretch=2*delta-1
    assert 1<stretch<F(3,2) and height>=1
    if (PI*height).lo<=Interval.point(3*stretch).hi:
        return F(0)
    pi_y=PI*height
    primary1=pi_y/(2*stretch)
    primary2=pi_y*stretch/2
    diff=F(bridge.exponential_point(primary1.lo).hi-bridge.exponential_point(primary2.hi).lo,SCALE)
    factor=sqrt_over(2*height)
    pi_over=F(pi_y.hi,SCALE)
    series=F(0)
    for n in range(-5,6):
        for l in range(-5,6):
            if (n+l)%2!=1 or (n==0 and abs(l)==1) or (abs(n)==1 and l==0):
                continue
            exponent=pi_y*(F(n*n,2)+F(l*l,2*stretch))
            value=F(bridge.exponential_point(exponent.lo).hi,SCALE)
            series+=value*(F(1,2)+pi_over*F(n*n+l*l,2))
    q=F(bridge.exponential_point(primary1.lo).hi,SCALE)
    ((s0,t0),(s2,t2),_)=gaussian_one_d(q)
    series+=t0*s0+pi_over*(t2*s0+t0*s2)
    aup=factor*(2*diff+(stretch-1)*series)
    z=F(bridge.exponential_point((PI*delta/(2*height)).hi).lo,SCALE)
    assert aup>0
    return (1+2*z)/aup


def main():
    o=bridge.arguments()
    assert F(1)<o.start and o.step>0 and 0<=o.first<o.last
    assert 5<=o.reference<=512 and 5<=o.witness<=220 and 2<=o.grid<=360
    assert 1<o.height<F(5,2) and 2<=o.witness_phases<=64
    assert F(1,50)<=o.radius_cap<=F(1,5)
    section=bridge.Section(o.reference,o.witness,o.grid,o.height,o.witness_phases)
    lower.phase_kernel=bands.phase_kernel
    bridge.base.INNER_L=section.witness
    start,end=o.start+o.step*o.first,o.start+o.step*o.last
    constants=moments(start,end,o.radius_cap)
    err=bridge.errors_for_witness(o.step,shape_moments(start,section.height),section)
    simple_cusp=bridge.cusp_ratio

    def improved_cusp(delta,height):
        previous=simple_cusp(delta,height)
        if height==section.height and delta<F(5,4):
            return max(previous,poissoned_cusp(delta,height))
        return previous

    bridge.cusp_ratio=improved_cusp
    elapsed=time.monotonic()
    edge=local_edges(start,section,o.radius_cap)
    for i in range(o.first,o.last):
        dlo,dhi=o.start+o.step*i,o.start+o.step*(i+1)
        next_edge=local_edges(dhi,section,o.radius_cap)
        alo,bhi,*modified=bridge.outer_edges(edge,next_edge,constants,o.step,section)
        ahi,blo=bridge.inner_reference(dlo,dhi,err,section)
        prof=remainder_profile(o.start+o.step*(i//8*8),min(end,o.start+o.step*((i//8+1)*8)))
        try:
            radius,gain,remainder=choose_radius(prof,o.radius_cap,alo,ahi,blo,bhi,
                      [(modified[k],modified[k+1]) for k in (0,2,4)])
        except ArithmeticError as failure:
            raise ArithmeticError(f"{failure} on {(dlo,dhi)}") from failure
        tree,margin,trials=bridge.shape_tree(dlo,dhi,alo,bhi,err,radius,section)
        local_floor,tree_floor=bridge.decimal_floor(gain),bridge.decimal_floor(margin)
        assert F(local_floor)>0 and F(tree_floor)>0
        print(json.dumps(dict(status="VERIFIED_CELL",i=i,density_lo=str(dlo),density_hi=str(dhi),
            a_reference_floor=bridge.decimal_floor(alo),
            b_reference_ceiling=str(F(math.ceil(bhi*10**12),10**12)),local_radius=str(radius),
            local_margin_floor=local_floor,shape_margin_floor=tree_floor,
            remainder_ceiling=str(F(math.ceil(remainder*10**12),10**12)),
            shape_tree=tree,new_rayleigh_trials=trials,elapsed_seconds=time.monotonic()-elapsed)),
            flush=True)
        edge=next_edge


if __name__=="__main__":
    main()

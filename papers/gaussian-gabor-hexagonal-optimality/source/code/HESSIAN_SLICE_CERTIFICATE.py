"""Rational all-phase Hessian and outer-shape check at density 6/5."""

from fractions import Fraction as F
from math import factorial
import json
import math

import numpy as np

import MID_FIBER_CERTIFICATE as fiber
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, exp_interval
from LOWER_REAL_MIDDLE_CERTIFICATE import metric_box


DELTA=F(6,5)
GRID=40
RADIUS=F(3,40)
HEIGHT=F(13,10)
GAMMA_A=F(11,200)
GAMMA_B=F(-3,1000)
ALO,AHI=F(1043,2000),F(1047,2000)
BLO,BHI=F(523,400),F(2619,2000)
TRUNCATED_TAIL=F(1,10**9)
ACTION=PI*DELTA/(2*fiber.HEXY)
PAIRS=fiber.INDICES


def tape(order,x,c):
    p=[ONE]
    for n in range(1,order+1):
        p.append(sum(-x*(c if k%2 else 1)*p[n-k]/factorial(k-1) for k in range(1,n+1))/n)
    return p


def shape_remainder():
    # At finite shells expand the two explicit angular extrema in d.
    order=13
    radius_complex=F(1,2)
    assert exp_interval(Interval.point(radius_complex)).hi<2*SCALE
    tail_each=RADIUS**(order-1)/radius_complex**(order+1)/(1-RADIUS/radius_complex)
    counts={j:0 for j in range(1,16)}
    for m in range(-6,7):
        for n in range(-6,7):
            j=m*m+m*n+n*n
            if j in counts:
                counts[j]+=1
    assert F(3,4)*49>15
    total=F(0)
    for j,count in counts.items():
        if count==0:
            continue
        u=ACTION*j
        w=exp_interval(-u)
        sign_bounds=[]
        for c1,c2 in ((1,F(-1,2)),(-1,F(1,2))):
            left,right=tape(order,u,c1),tape(order,u,c2)
            coefficients=[w*(left[k]+2*right[k])/3 for k in range(3,order+1)]
            bound=sum(F(max(abs(c.lo),abs(c.hi)),SCALE)*RADIUS**(k-2)
                      for k,c in enumerate(coefficients,3))
            sign_bounds.append(bound+tail_each)
        total+=count*max(sign_bounds)
    assert ACTION.hi<Interval.point(F(9,4)).lo
    z=F(exp_interval(-ACTION/exp_interval(Interval.point(RADIUS))).hi,SCALE)
    assert z<F(1,6)
    total+=160*16**3*z**16/(1-2*z)
    return total


def intervals(x,y):
    powers=metric_box(x,y)
    result=[]
    for key in PAIRS:
        arg=-PI*DELTA*powers[key]/2
        low=exp_interval(Interval(arg.lo,arg.lo))
        high=exp_interval(Interval(arg.hi,arg.hi))
        result.append(Interval(low.lo,high.hi))
    return tuple(result)


def exact_rayleigh(density,phase,weights,index):
    q=density.denominator
    tab=fiber.phase_rows(density,phase)
    mat=fiber.matrix(q,tab,weights)
    v=np.linalg.eigh(fiber.midpoint(mat))[1][:,index]
    return ONE+sum(w*c for w,c in zip(weights,fiber.rayleigh_coefficients(v,tab)))


def phase_enclosures():
    q=DELTA.denominator
    weights=intervals(Interval.point(F(1,2)),fiber.HEXY)
    u=[ACTION*(m*m+m*n+n*n) for m,n in PAIRS]
    hessian=[w*(x.square()-2*x)/4 for w,x in zip(weights,u)]
    minus=[w-h for w,h in zip(weights,hessian)]
    def moment(entries):
        return 2*sum(F(max(abs(c.lo),abs(c.hi)),SCALE)*(m*m+n*n)
                     for (m,n),c in zip(PAIRS,entries))

    assert max(moment(v) for v in (weights,minus))*F(44,7*q)**2<10
    z=F(exp_interval(-ACTION).hi,SCALE)
    assert 160*27**3*z**27/(1-2*z)<TRUNCATED_TAIL
    # Carry stationary-phase interpolation and both polynomial Fourier tails.
    error=F(10,4*GRID*GRID)+2*TRUNCATED_TAIL
    best_a=(math.inf,None)
    best_b=(-math.inf,None)
    for i in range(GRID):
        for j in range(GRID):
            phase=F(i,GRID),F(j,GRID)
            row=fiber.phase_rows(DELTA,phase)
            mat=fiber.matrix(q,row,weights)
            low,high=np.linalg.eigvalsh(fiber.midpoint(mat))[[0,-1]]
            if low<best_a[0]:
                best_a=low,phase
            if high>best_b[0]:
                best_b=high,phase
            assert fiber.shifted_positive(mat,ALO+error,1)
            assert fiber.shifted_positive(mat,BHI-error,-1)
            shape=fiber.matrix(q,row,minus)
            assert fiber.shifted_positive(shape,AHI+GAMMA_A+error,1)
            assert fiber.shifted_positive(shape,BLO-GAMMA_B-error,-1)
    assert exact_rayleigh(DELTA,best_a[1],weights,0).hi<Interval.point(AHI-TRUNCATED_TAIL).lo
    assert exact_rayleigh(DELTA,best_b[1],weights,-1).lo>Interval.point(BLO+TRUNCATED_TAIL).hi
    return best_a[1],best_b[1]


def local_box(x,y):
    entry=(F(1,2)-x).square()
    f=exp_interval(Interval.point(RADIUS))
    cosh=(f+ONE/f)/2
    for endpoint in (y.lo,y.hi):
        h=Interval(endpoint,endpoint)
        if ((h+(F(3,4)+entry)/h)/(2*fiber.HEXY)).hi>cosh.lo:
            return False
    return True


def best_witnesses(x,y,a_phase,b_phase):
    approximate=fiber.GaussianFiber(DELTA,x,y,radius=fiber.RADIUS)
    phases=[(F(i,4),F(j,4)) for i in range(4) for j in range(4)]
    phases.extend((a_phase,b_phase))
    values,vectors=np.linalg.eigh(approximate.matrices(np.array(phases,dtype=float)))
    i,j=np.argmin(values[:,0]),np.argmax(values[:,-1])
    return (phases[i],vectors[i,:,0]),(phases[j],vectors[j,:,-1])


def cover(a_phase,b_phase):
    assert F(5,4)/F(433,500)+F(433,500)<F(5,2)
    assert F(5,4)/HEIGHT+HEIGHT<F(5,2)
    z=exp_interval(-PI*DELTA/(2*HEIGHT))
    assert z.hi<SCALE//2 and BHI<3*ALO
    z4=z.square().square()
    assert ((2*z-z4)/(ONE+z4)).lo>Interval.point((BHI-ALO)/(BHI+ALO)).hi
    stack=[(F(0),F(1,2),F(433,500),HEIGHT,0)]
    counts=dict(split=0,local=0,reduced_excluded=0,rayleigh=0)
    min_margin=math.inf
    while stack:
        x0,x1,y0,y1,depth=stack.pop()
        if x1*x1+y1*y1<1:
            counts['reduced_excluded']+=1
            continue
        x,y=Interval.hull(x0,x1),Interval.hull(y0,y1)
        if local_box(x,y):
            counts['local']+=1
            continue
        weights=intervals(x,y)
        vals=[]
        for phase,witness in best_witnesses(float((x0+x1)/2),float((y0+y1)/2),a_phase,b_phase):
            table=fiber.phase_rows(DELTA,phase)
            vals.append(ONE+sum(w*c for w,c in zip(weights,fiber.rayleigh_coefficients(witness,table))))
        a,b=vals
        label=ALO*(b-TRUNCATED_TAIL)-BHI*(a+TRUNCATED_TAIL)
        if label.lo>0:
            counts['rayleigh']+=1
            min_margin=min(min_margin,F(label.lo,SCALE))
            continue
        assert depth<24 and counts['split']<3000,(x0,x1,y0,y1)
        counts['split']+=1
        if x1-x0>y1-y0:
            mid=(x0+x1)/2
            stack.extend(((x0,mid,y0,y1,depth+1),(mid,x1,y0,y1,depth+1)))
        else:
            mid=(y0+y1)/2
            stack.extend(((x0,x1,y0,mid,depth+1),(x0,x1,mid,y1,depth+1)))
    assert counts['local']>0 and sum(counts.values())==2*counts['split']+1
    return counts,float(min_margin)


def main():
    tail=shape_remainder()
    assert GAMMA_A>tail>GAMMA_B
    assert (GAMMA_A-tail)/AHI+(GAMMA_B-tail)/BLO>0, float(tail)
    print(json.dumps(dict(local_candidate_radius=str(RADIUS),relative_shell_error_upper=float(tail))),flush=True)
    a_phase,b_phase=phase_enclosures()
    print(json.dumps(dict(status='VERIFIED_HESSIAN',a_phase=list(map(str,a_phase)),b_phase=list(map(str,b_phase)))),flush=True)
    counts,margin=cover(a_phase,b_phase)
    print(json.dumps(dict(status='VERIFIED_ALL_SHAPES',density=str(DELTA),counts=counts,
                          minimum_rational_sign_margin_display=margin)),flush=True)


if __name__=='__main__':
    main()

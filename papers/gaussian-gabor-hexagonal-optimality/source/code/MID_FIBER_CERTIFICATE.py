"""Finite-rational-slice certificate for AIM 449 on the reduced shape domain.

Approximate eigenvalues only choose rational pivots and approximate
eigenvectors only choose trial vectors. All acceptance tests are outward
integer intervals, exact inequalities or analytic tail bounds.
"""

from fractions import Fraction as F
from pathlib import Path
import json
import math
import sys
import time

import numpy as np

from MID_FIBER_INTERVAL import (
    Interval, ONE, ZERO, PI, SQRT3, SCALE, cis, exp_interval,
    cadd, csub, cmul, cscale, conj, norm2,
)
from rational_fiber import GaussianFiber
from SHELL_ENDPOINT_CERTIFICATE import exp_bounds, shell_series_majorant


DIRECTORY = Path(__file__).resolve().parent
RADIUS = 5
TAIL = F(1,10**9)
PHASE_GRID = 20
HEIGHT_LIMIT = F(11,10)
DEFORMATION = F(2,5)
HEXY = SQRT3/2
COSH_DEFORMATION = (
    exp_interval(Interval.point(DEFORMATION))
    + exp_interval(Interval.point(-DEFORMATION))
)/2
INDICES = tuple(
    (m,n) for m in range(0,RADIUS+1) for n in range(-RADIUS,RADIUS+1)
    if m>0 or n>0
)


def check_analytic_constants():
    a,d = F(19,6),DEFORMATION
    t_lo,t_hi = exp_bounds(d)
    w = exp_bounds(-a)[1]
    qm = 1/t_hi
    qp = (3*t_lo+qm)/4
    qs = (t_hi+3/t_lo)/4
    assert t_hi<F(3,2) and w<F(1,23)
    assert 6*(w**2+w**3)+shell_series_majorant(w)/w<F(1,50)
    gain = (exp_bounds(a*(1-t_hi))[0]+2*exp_bounds(a*(1-qs))[0]-3)/3
    assert gain>0
    tail34 = sum(
        2*(exp_bounds(a*(1-j*qm))[1]+2*exp_bounds(a*(1-j*qp))[1]
           -3*exp_bounds(-a*(j-1))[0])
        for j in (3,4)
    )
    tail = tail34+exp_bounds(a)[1]*shell_series_majorant(exp_bounds(-a*qm)[1])
    assert tail<F(19,10)*gain
    assert 2*(6*w+18*w**3+24*w**4+16*49*w**7/(1-2*w))<F(3,5)
    return {"local_gain_lower":float(gain),"local_tail_upper":float(tail)}


def weights(delta,x,y):
    return tuple(exp_interval((-PI*delta/2)*((m+x*n).square()/y+y*n*n)) for m,n in INDICES)


def phase_rows(density,phase):
    p,q = density.numerator,density.denominator
    a,b = phase
    return tuple(tuple(
        ((column+m)%q,column,cis(((a*m+b*n+p*n*column)/q+F(p*m*n,2*q))%1))
        for column in range(q)
    ) for m,n in INDICES)


def matrix(q,phase_table,coefficients):
    output = [[(ONE if i==j else ZERO,ZERO) for j in range(q)] for i in range(q)]
    for w, rows in zip(coefficients,phase_table):
        for row,col,phase in rows:
            val = cscale(phase,w)
            if row == col:
                output[row][col] = (output[row][col][0]+2*val[0],ZERO)
            else:
                output[row][col] = cadd(output[row][col],val)
                output[col][row] = cadd(output[col][row],conj(val))
    return output


def midpoint(values):
    return np.array([[complex(x.mid(),y.mid()) for x,y in row] for row in values])


def shifted_positive(matrix,shift,sign):
    """Exact interval LDL positivity test for sign*(M-shift I)."""
    q = len(matrix)
    lower = [
        [
            cscale(csub(matrix[i][j],(Interval.point(shift),ZERO)) if i==j else matrix[i][j],sign)
            for j in range(i+1)
        ] for i in range(q)
    ]
    for k in range(q):
        pivot = lower[k][k][0]
        if pivot.lo <= 0:
            return False
        reciprocal = ONE/pivot
        for i in range(k+1,q):
            ri = lower[i][k]
            lower[i][i] = (lower[i][i][0]-norm2(ri)*reciprocal,ZERO)
            for j in range(k+1,i):
                lower[i][j] = csub(lower[i][j],cscale(cmul(ri,conj(lower[j][k])),reciprocal))
    return True


def reference(density):
    q=density.denominator
    coeff=weights(density,Interval.point(F(1,2)),HEXY)
    min_a,max_b=math.inf,-math.inf
    for i in range(PHASE_GRID):
        for j in range(PHASE_GRID):
            phase = (F(i,PHASE_GRID),F(j,PHASE_GRID))
            exact = matrix(q,phase_rows(density,phase),coeff)
            values = np.linalg.eigvalsh(midpoint(exact))
            lo = F(math.floor(float(values[0])*10**8)-3,10**8)
            hi = F(math.ceil(float(values[-1])*10**8)+3,10**8)
            assert shifted_positive(exact,lo,1) and shifted_positive(exact,hi,-1)
            if lo<min_a: min_a,a_phase=lo,phase
            if hi>max_b: max_b,b_phase=hi,phase
    phase_error = F(6,q*q*PHASE_GRID**2)
    return min_a-phase_error-TAIL,max_b+phase_error+TAIL,a_phase,b_phase


def local_box(x,y):
    trace_half = (y.square()+HEXY.square()+(F(1,2)-x).square())/(2*y*HEXY)
    return trace_half.hi<=COSH_DEFORMATION.lo


def rayleigh_coefficients(vector,table):
    v=tuple((Interval.point(float(z.real)),Interval.point(float(z.imag))) for z in vector)
    denominator=sum(norm2(z) for z in v)
    assert denominator.lo>0
    return tuple(
        sum(cmul(cmul(conj(v[row]),c),v[j])[0] for row,j,c in rows)*2/denominator
        for rows in table
    )


def cell_margin(density,box,phase_data,ref_a,ref_b):
    x0,x1,y0,y1=box
    x,y=Interval.hull(x0,x1),Interval.hull(y0,y1)
    coeff=weights(density,x,y)
    phases=tuple(pair[0] for pair in phase_data)
    approximate=GaussianFiber(density,float((x0+x1)/2),float((y0+y1)/2),radius=RADIUS)
    lo,hi=np.linalg.eigh(approximate.matrices(np.array(phases,dtype=float)))[1]
    pa=rayleigh_coefficients(lo[:,0],phase_data[0][1])
    pb=rayleigh_coefficients(hi[:,-1],phase_data[1][1])
    a_test=ONE+sum(w*u for w,u in zip(coeff,pa))
    b_test=ONE+sum(w*v for w,v in zip(coeff,pb))
    return (b_test-TAIL)*ref_a-(a_test+TAIL)*ref_b


def cover(density,ref_a,ref_b,a_phase,b_phase):
    z=exp_interval(-PI*density/(2*HEIGHT_LIMIT))
    z2=z.square()
    z4=z2.square()
    lhs=(2*z-z4)/(ONE+z4)
    rhs=Interval.point((ref_b-ref_a)/(ref_b+ref_a))
    assert z.hi<Interval.point(F(1,2)).lo and lhs.lo>rhs.hi
    phases = [(p,phase_rows(density,p)) for p in (a_phase,b_phase)]
    counts=dict(local=0,reduced_excluded=0,rayleigh=0,split=0)
    boxes=[(F(0),F(1,2),F(433,500),HEIGHT_LIMIT,0)]
    min_margin=math.inf
    while boxes:
        x0,x1,y0,y1,depth=boxes.pop()
        if x1**2+y1**2<1:
            counts["reduced_excluded"]+=1
            continue
        if local_box(Interval.hull(x0,x1),Interval.hull(y0,y1)):
            counts["local"]+=1
            continue
        margin=cell_margin(density,(x0,x1,y0,y1),phases,ref_a,ref_b)
        if margin.lo>0:
            counts["rayleigh"]+=1
            min_margin=min(min_margin,margin.lo)
            continue
        if depth>=18 or sum(counts.values())>=12000:
            raise ArithmeticError(f"Unresolved shape box at {density}: {(x0,x1,y0,y1)} with lower margin {margin.lo/SCALE}")
        counts["split"]+=1
        if x1-x0>y1-y0:
            midpoint_x=(x0+x1)/2
            boxes.extend(((x0,midpoint_x,y0,y1,depth+1),(midpoint_x,x1,y0,y1,depth+1)))
        else:
            midpoint_y=(y0+y1)/2
            boxes.extend(((x0,x1,y0,midpoint_y,depth+1),(x0,x1,midpoint_y,y1,depth+1)))
    assert counts["rayleigh"]>0 and counts["rayleigh"]+counts["local"]+counts["reduced_excluded"]==counts["split"]+1
    return counts,min_margin/SCALE


def main():
    start=time.monotonic()
    density=F(sys.argv[1]) if len(sys.argv)>1 else F(7,4)
    assert F(7,4)<=density<2 and 4<=density.denominator<=12
    exact_constants=check_analytic_constants()
    a,b,pa,pb=reference(density)
    counts,margin=cover(density,a,b,pa,pb)
    print(json.dumps(dict(
        density=str(density), status="FINITE_INTERVAL_CERTIFICATE_PASSED",
        analytic_constants=exact_constants,
        radius=RADIUS, phase_grid=PHASE_GRID, gaussian_operator_tail=str(TAIL),
        reference_lower_frame_bound=str(a), reference_upper_frame_bound=str(b),
        shape_height_limit=str(HEIGHT_LIMIT), local_deformation_radius=str(DEFORMATION),
        lower_reference_grid_phase=list(map(str,pa)),upper_reference_grid_phase=list(map(str,pb)),
        shape_tree=counts,minimum_cell_margin=margin,
        wall_seconds=time.monotonic()-start,
    ),indent=2))


if __name__=="__main__":
    main()

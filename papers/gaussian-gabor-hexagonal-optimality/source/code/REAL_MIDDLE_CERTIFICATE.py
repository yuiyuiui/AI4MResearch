"""All-phase banded interval certificate on real density cells of AIM 449."""

from fractions import Fraction as F
from pathlib import Path
import json
import math
import sys
import time

import numpy as np

from MID_FIBER_INTERVAL import (
    Interval, ONE, ZERO, PI, SCALE, cis, exp_interval,
    cadd, csub, cmul, cscale, conj, norm2,
)
from MID_FIBER_CERTIFICATE import HEXY, TAIL, local_box, check_analytic_constants
from finite_sections import GaussianSections
from SHELL_ENDPOINT_CERTIFICATE import exp_bounds


DIRECTORY = Path(__file__).resolve().parent
REFERENCE_L = 16
INNER_L = 8
N = 5
GRID = 24
YMAX = F(23,20)
STEP = F(1,240)
START = F(7,4)
CELLS = 60
PAIRS = tuple((m,n) for m in range(0,N+1) for n in range(-N,N+1) if m>0 or n>0)


def check_constants():
    answer = check_analytic_constants()
    # Admissible metrics under YMAX have trace <5/2 and eigenvalues in (1/2,2).
    assert F(5,4)/F(433,500)+F(433,500)<F(5,2)
    assert F(5,4)/YMAX+YMAX<F(5,2)
    assert F(314159,100000)*START/4>F(27,20)
    s0,s2,s4 = (
        (1 if p==0 else 0)
        + 2*sum(n**p*exp_bounds(-F(27,20)*n*n)[1] for n in range(1,5))
        + 4*5**p*exp_bounds(-F(27,20)*25)[1] for p in (0,2,4)
    )
    assert s0*s2 < F(9,10)
    assert 2*s4*s0+2*s2**2 < 3
    return answer


def weights(delta,x,y):
    return {
        (m,n):exp_interval((-PI*delta/2)*((m+x*n).square()/y+y*n*n))
        for m,n in PAIRS
    }


def lower_matrix(delta,phase,length,coeff):
    lower=[]
    for j in range(-length,length+1):
        row={}
        diagonal=ONE+sum(2*coeff[0,n]*cis((n*(phase+delta*j))%1)[0] for n in range(1,N+1))
        row[j+length]=(diagonal,ZERO)
        for m in range(1,min(N,j+length)+1):
            entry=(ZERO,ZERO)
            shift=phase+delta*(j-F(m,2))
            for n in range(-N,N+1):
                entry=cadd(entry,cscale(cis((n*shift)%1),coeff[m,n]))
            row[j-m+length]=entry
        lower.append(row)
    return lower


def convert(matrix):
    numerical=np.zeros((len(matrix),len(matrix)),dtype=complex)
    for i,row in enumerate(matrix):
        for j,(x,y) in row.items():
            value=complex(x.mid(),y.mid())
            numerical[i,j]=value
            numerical[j,i]=value.conjugate()
    return numerical


def positive(matrix,shift,sign):
    lower=[{
        j:cscale(csub(entry,(Interval.point(shift),ZERO)) if i==j else entry,sign)
        for j,entry in row.items()
    } for i,row in enumerate(matrix)]
    for k in range(len(lower)):
        pivot=lower[k][k][0]
        if pivot.lo<=0:
            return False
        reciprocal=ONE/pivot
        for i in range(k+1,min(k+N+1,len(lower))):
            ri=lower[i][k]
            lower[i][i]=(lower[i][i][0]-norm2(ri)*reciprocal,ZERO)
            for j in range(k+1,i):
                lower[i][j]=csub(lower[i][j],cscale(cmul(ri,conj(lower[j][k])),reciprocal))
    return True


def reference_at(delta):
    w=weights(delta,Interval.point(F(1,2)),HEXY)
    lower,upper=math.inf,-math.inf
    matrices=[]
    for j in range(GRID):
        phase=F(j,GRID)
        matrix=lower_matrix(delta,phase,REFERENCE_L,w)
        matrices.append(matrix)
        e=np.linalg.eigvalsh(convert(matrix))
        lo=F(math.floor(float(e[0])*10**8)-10000,10**8)
        hi=F(math.ceil(float(e[-1])*10**8)+10000,10**8)
        lower=min(lower,lo)
        upper=max(upper,hi)
    for matrix in matrices:
        assert positive(matrix,lower,1) and positive(matrix,upper,-1)
    return lower,upper


def trial(density,x,y):
    approximate=GaussianSections(float(density),float(x),float(y),radius=N)
    best_a,best_b=math.inf,-math.inf
    for j in range(8):
        phase=F(j,8)
        values,vectors=np.linalg.eigh(approximate.matrix(float(phase),INNER_L)[0])
        if values[0]<best_a:
            best_a=values[0]
            left=phase,vectors[:,0]
        if values[-1]>best_b:
            best_b=values[-1]
            right=phase,vectors[:,-1]
    return left,right


def contraction(delta,phase,vector):
    v=tuple((Interval.point(float(z.real)),Interval.point(float(z.imag))) for z in vector)
    den=sum(norm2(z) for z in v)
    assert den.lo>0
    out={}
    for m,n in PAIRS:
        total=ZERO
        for i in range(m,len(v)):
            j=i-INNER_L
            adjoint=cmul(conj(v[i]),v[i-m])
            total+=cmul(adjoint,cis((n*(phase+delta*(j-F(m,2))))%1))[0]
        out[m,n]=2*total/den
    return out


def trial_bounds(dlo,dhi,x,y):
    (pa,va),(pb,vb)=trial((dlo+dhi)/2,F(x.lo+x.hi,2*SCALE),F(y.lo+y.hi,2*SCALE))
    output=[]
    for delta in (dlo,dhi):
        w=weights(delta,x,y)
        ca=contraction(delta,pa,va)
        cb=contraction(delta,pb,vb)
        a=ONE+sum(w[k]*ca[k] for k in PAIRS)
        b=ONE+sum(w[k]*cb[k] for k in PAIRS)
        output.append((F(a.hi,SCALE),F(b.lo,SCALE)))
    interpolation=F(36*INNER_L**2+30,8)*(dhi-dlo)**2
    return max(a for a,_ in output)+interpolation+TAIL,min(b for _,b in output)-interpolation-TAIL


def cover(dlo,dhi,a_ref,b_ref):
    z=exp_interval(-PI*dhi/(2*YMAX))
    z4=z.square().square()
    distortion=(2*z-z4)/(ONE+z4)
    assert distortion.lo>Interval.point((b_ref-a_ref)/(b_ref+a_ref)).hi
    counts=dict(local=0,reduced_excluded=0,cusp_excluded=0,rayleigh=0,split=0)
    boxes=[(F(0),F(1,2),F(433,500),YMAX,0)]
    margin_min=math.inf
    while boxes:
        x0,x1,y0,y1,depth=boxes.pop()
        if x1*x1+y1*y1<1:
            counts["reduced_excluded"]+=1
            continue
        x=Interval.hull(x0,x1)
        y=Interval.hull(y0,y1)
        if local_box(x,y):
            counts["local"]+=1
            continue
        z=exp_interval(-PI*dhi/(2*y0))
        z4=z.square().square()
        if ((2*z-z4)/(ONE+z4)).lo>Interval.point((b_ref-a_ref)/(b_ref+a_ref)).hi:
            counts["cusp_excluded"]+=1
            continue
        a,b=trial_bounds(dlo,dhi,x,y)
        margin=a_ref*b-b_ref*a
        if margin>0:
            counts["rayleigh"]+=1
            margin_min=min(margin_min,margin)
            continue
        if depth>=18 or sum(counts.values())>=10000:
            raise ArithmeticError(f"Unresolved cell {(dlo,dhi,x0,x1,y0,y1)}: margin {float(margin)}")
        counts["split"]+=1
        if x1-x0>y1-y0:
            mid=(x0+x1)/2
            boxes.extend(((x0,mid,y0,y1,depth+1),(mid,x1,y0,y1,depth+1)))
        else:
            mid=(y0+y1)/2
            boxes.extend(((x0,x1,y0,mid,depth+1),(x0,x1,mid,y1,depth+1)))
    assert counts["rayleigh"]>0 and sum(v for k,v in counts.items() if k!="split")==counts["split"]+1
    return counts,float(margin_min)


def main():
    check_constants()
    low,high=map(int,sys.argv[1:]) if len(sys.argv)>1 else (0,CELLS)
    assert 0<=low<high<=CELLS
    start=time.monotonic()
    bounds=reference_at(START+STEP*low)
    for i in range(low,high):
        dlo,dhi=START+STEP*i,START+STEP*(i+1)
        right=reference_at(dhi)
        outer_error=F(1,4*REFERENCE_L**2)+F(1,GRID**2)+TAIL+F(8*REFERENCE_L**2+10,8)*(dhi-dlo)**2
        a_ref=min(bounds[0],right[0])-outer_error
        b_ref=max(bounds[1],right[1])+outer_error
        assert a_ref>0
        count,margin=cover(dlo,dhi,a_ref,b_ref)
        print(json.dumps(dict(
            status="VERIFIED_CELL",i=i,density_lo=str(dlo),density_hi=str(dhi),
            a_reference_floor=str(a_ref),b_reference_ceiling=str(b_ref),
            shape_tree=count,minimum_margin=margin,elapsed_seconds=time.monotonic()-start,
        )),flush=True)
        bounds=right


if __name__=="__main__":
    main()

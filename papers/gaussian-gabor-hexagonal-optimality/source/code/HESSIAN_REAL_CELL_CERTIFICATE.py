"""All-real bridge pilot for the modified-operator local shape comparison."""

from fractions import Fraction as F
import json
import math
import sys

import numpy as np

import HESSIAN_SLICE_CERTIFICATE as slice_proof
import LOWER_REAL_MIDDLE_CERTIFICATE as lower
import REAL_MIDDLE_CERTIFICATE as base
from MID_FIBER_INTERVAL import Interval, ONE, PI, SCALE, exp_interval
from VARIANCE_LOCAL_CERTIFICATE import exp_bounds


DLO=F(121,100)
DHI=DLO+F(1,6000)
STEP=DHI-DLO
LOCAL=F(17,200)
LR,LI,GRID=70,34,114
YMAX=F(13,10)
CANDIDATE_C=F(19,20)
CANDIDATE_MOMENT=F(9,5)
CANDIDATE_FOURTH=8


def max_abs(x):
    return F(max(abs(x.lo),abs(x.hi)),SCALE)


def polynomial_coefficients(s):
    w=exp_interval(-s)
    three=(
        ONE+s/2-s.square()/4,
        -F(1,2)-s+s.square()/4,
        -F(1,2)+3*s/2-s.square()/4,
    )
    return w,*(w*p for p in three)


def check_constants():
    a=PI*Interval.hull(DLO,DHI)/(2*base.HEXY)
    z=F(exp_interval(-a).hi,SCALE)
    assert z<F(1,8)
    assert 160*27**3*z**27/(1-2*z)<base.TAIL
    counts={j:0 for j in range(1,16)}
    for m in range(-6,7):
        for n in range(-6,7):
            j=m*m+m*n+n*n
            if j in counts:
                counts[j]+=1
    hop_f=hop_m=hop_m_derivative=mass_f=mass_m=F(0)
    alpha2=PI.square()/3
    for j,count in counts.items():
        w,p,p1,p2=map(max_abs,polynomial_coefficients(a*j))
        volume=F(2,3)*j*count
        hop_f+=volume*w
        hop_m+=volume*p
        hop_m_derivative+=volume*(p+p1)
        factor=F(alpha2.hi,SCALE)*j*j*count
        mass_f+=factor*w
        mass_m+=factor*(p1+p2)
    # For higher shells each checked summand is at most 4096*j^5*z^j.
    tail=4096*16**5*z**16/(1-2*z)
    assert hop_f+tail<F(11,20) and mass_f+tail<10
    assert hop_m+tail<2 and hop_m_derivative+tail<4 and mass_m+tail<100
    c=CANDIDATE_C
    assert (PI*DLO/4).lo>Interval.point(c).hi
    s0,s2,s4=(
        (1 if p==0 else 0)
        + 2*sum(n**p*exp_bounds(-c*n*n)[1] for n in range(1,5))
        + 4*5**p*exp_bounds(-c*25)[1] for p in (0,2,4)
    )
    assert s0*s2<CANDIDATE_MOMENT and 2*s0*s4+2*s2*s2<CANDIDATE_FOURTH
    assert F(5,4)/F(433,500)+F(433,500)<F(5,2)
    assert F(5,4)/base.YMAX+base.YMAX<F(5,2)


def modified_reference(delta):
    a=PI*delta/(2*base.HEXY)
    coeff={(m,n):polynomial_coefficients(a*(m*m+m*n+n*n))[1] for m,n in base.PAIRS}
    lower_bound,upper_bound=math.inf,-math.inf
    matrices=[]
    for i in range(GRID//2+1):
        mat=base.lower_matrix(delta,F(i,GRID),LR,coeff)
        matrices.append(mat)
        a_h,b_h=np.linalg.eigvalsh(base.convert(mat))[[0,-1]]
        lower_bound=min(lower_bound,F(math.floor(float(a_h)*10**8)-10000,10**8))
        upper_bound=max(upper_bound,F(math.ceil(float(b_h)*10**8)+10000,10**8))
    assert all(base.positive(mat,lower_bound,1) and base.positive(mat,upper_bound,-1) for mat in matrices)
    return lower_bound,upper_bound


def check_local(a_lo,a_hi,b_lo,b_hi):
    bounds=[modified_reference(d) for d in (DLO,DHI)]
    allowance=F(5,2*LR**2)+F(10,GRID**2)+base.TAIL+F(160*LR**2+100,8)*STEP**2
    m_lo=min(x[0] for x in bounds)-allowance
    m_hi=max(x[1] for x in bounds)+allowance
    slice_proof.ACTION=PI*Interval.hull(DLO,DHI)/(2*base.HEXY)
    slice_proof.RADIUS=LOCAL
    tail=slice_proof.shape_remainder()
    low_gain=m_lo-a_hi-tail
    high_gain=b_lo-m_hi-tail
    assert low_gain>0 and a_lo<a_hi<b_lo<b_hi
    local_margin=low_gain/a_hi+high_gain/(b_lo if high_gain<0 else b_hi)
    assert local_margin>0,(float(local_margin),float(tail),float(low_gain),float(high_gain))
    return m_lo,m_hi,local_margin


def main():
    base.REFERENCE_L,base.INNER_L,base.GRID,base.YMAX=LR,LI,GRID,YMAX
    check_constants()
    base.weights=lower.weights
    base.contraction=lower.contraction
    trial=base.trial_bounds
    derivative=40*CANDIDATE_MOMENT*LI**2+10*CANDIDATE_FOURTH
    add=(derivative-F(36*LI**2+30))*STEP**2/8

    def candidate_bounds(dlo,dhi,x,y):
        a,b=trial(dlo,dhi,x,y)
        return a+add,b-add

    base.trial_bounds=candidate_bounds
    references=[lower.reference_at(d) for d in (DLO,DHI)]
    slack=F(11,16*LR**2)+F(11,4*GRID**2)+base.TAIL+F(22*LR**2+10,8)*STEP**2
    a_lo=min(v[0] for v in references)-slack
    b_hi=max(v[1] for v in references)+slack
    a_hi,b_lo=candidate_bounds(DLO,DHI,Interval.point(F(1,2)),base.HEXY)
    m_lo,m_hi,margin=check_local(a_lo,a_hi,b_lo,b_hi)
    print(json.dumps(dict(status='VERIFIED_LOCAL_COMPARISON',density_lo=str(DLO),density_hi=str(DHI),
        radius=str(LOCAL),a_lo=str(a_lo),a_hi=str(a_hi),b_lo=str(b_lo),b_hi=str(b_hi),
        m_lo=str(m_lo),m_hi=str(m_hi),local_margin_display=float(margin))),flush=True)
    base.local_box=slice_proof.local_box
    assert 0<a_lo<b_hi<3*a_lo
    assert exp_interval(-PI*DLO/(2*base.YMAX)).hi<SCALE//2
    count,margin=base.cover(DLO,DHI,a_lo,b_hi)
    print(json.dumps(dict(status='VERIFIED_CELL',density_lo=str(DLO),density_hi=str(DHI),
        shape_tree=count,minimum_margin=margin)),flush=True)


if __name__=='__main__':
    if sys.argv[1:]==['--below-six-fifths']:
        DLO,STEP=F(7,6),F(1,7500)
        DHI=DLO+STEP
        LOCAL=F(7,100)
        LR,LI,GRID=78,38,120
        YMAX=F(27,20)
        CANDIDATE_C=F(9,10)
        CANDIDATE_MOMENT=F(2)
        CANDIDATE_FOURTH=9
    else:
        assert len(sys.argv)==1
    main()

"""Dyadic trigonometric and banded Cholesky bounds for the AIM 449 bridge."""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial, floor, ceil

import numpy as np
from scipy.linalg import cholesky_banded, eig_banded

from MID_FIBER_INTERVAL import PI, SCALE


TRIG_SCALE = 1 << 30
WEIGHT_SCALE = 1 << 26
CHOLESKY_SCALE = 1 << 28
MATRIX_SCALE = TRIG_SCALE * WEIGHT_SCALE
PHASE_SCALE = 1 << 20
RESIDUAL_PAD = F(1, 1 << 17)
PI_HALF_INT = (PI.lo + PI.hi) * TRIG_SCALE // (4 * SCALE)
TRIG_ERROR = F(24, TRIG_SCALE)

assert CHOLESKY_SCALE**2 == MATRIX_SCALE
assert max(
    abs(2 * PI_HALF_INT * SCALE - endpoint * TRIG_SCALE)
    for endpoint in (PI.lo, PI.hi)
) <= 3 * SCALE
assert TRIG_SCALE * F(4, 5)**17 / factorial(17) < 1

COS_COEFFICIENTS = tuple((-1)**j * TRIG_SCALE // factorial(2*j) for j in range(9))
SIN_COEFFICIENTS = tuple((-1)**j * TRIG_SCALE // factorial(2*j+1) for j in range(9))


def evaluate_even_polynomial(square, coefficients):
    result = np.full_like(square, coefficients[-1])
    for coefficient in reversed(coefficients[:-1]):
        result = coefficient + square * result // TRIG_SCALE
    return result


def integer_cis(numerator, denominator):
    """Quantize rational turns, with coordinate error bounded by 16 / TRIG_SCALE."""
    assert 0 < denominator <= 10**8
    assert numerator.dtype == np.int64
    turn = numerator % denominator
    quadrant = (8 * turn + denominator) // (2 * denominator)
    centered = 4 * turn - quadrant * denominator
    x = (PI_HALF_INT * centered) // denominator
    square = x*x // TRIG_SCALE
    assert 3 * int(square.max()) < 2 * TRIG_SCALE
    cosine = evaluate_even_polynomial(square, COS_COEFFICIENTS)
    sine = x * evaluate_even_polynomial(square, SIN_COEFFICIENTS) // TRIG_SCALE
    quadrant = quadrant % 4
    c = np.choose(quadrant, (cosine, -sine, -cosine, sine))
    s = np.choose(quadrant, (sine, cosine, -sine, -cosine))
    assert np.max(np.abs(c)) <= TRIG_SCALE+16 and np.max(np.abs(s)) <= TRIG_SCALE+16
    return c,s


def phase_table(delta, phase_nums, phase_den, indices, m, ns):
    p,q = delta.numerator, delta.denominator
    assert abs(p)<=10**8 and q<=10**8 and 0<phase_den<=10000
    assert int(np.max(np.abs(indices)))<=10000 and max(abs(n) for n in ns)<=8
    assert len(phase_nums) and np.min(phase_nums)>=0 and np.max(phase_nums)<=phase_den
    shift = 2*q*phase_nums[:, None] + p*phase_den*(2*indices[None, :]+m)
    return integer_cis(shift[..., None] * np.array(ns, dtype=np.int64), 2*q*phase_den)


@lru_cache(maxsize=256)
def phase_kernel(delta, phase, length):
    """Produce the exact consumer's phase layout at its smaller integer scale."""
    answer=[]
    for m in range(6):
        ns=list(range(-5,6) if m else range(1,6))
        columns=np.arange(-length,length-m+1,dtype=np.int64)
        c,s=phase_table(delta,np.array([phase.numerator],dtype=np.int64),phase.denominator,
                       columns,m,ns)
        down=TRIG_SCALE//PHASE_SCALE
        assert F(16,TRIG_SCALE)+F(1,PHASE_SCALE)<F(2,PHASE_SCALE)
        answer.append(np.stack((c[0].T//down,s[0].T//down),axis=-1))
    return answer


def quantized_weights(coefficients):
    exact={}
    error=F(0)
    for key,weight in coefficients.items():
        integer=(weight.lo+weight.hi)*WEIGHT_SCALE//(2*SCALE)
        assert abs(integer)<=WEIGHT_SCALE
        quantization=max(
            integer*SCALE-weight.lo*WEIGHT_SCALE,
            weight.hi*WEIGHT_SCALE-integer*SCALE,
        )
        error+=2*(F(quantization,SCALE*WEIGHT_SCALE)
                  +F(abs(integer),WEIGHT_SCALE)*TRIG_ERROR)
        exact[key]=integer
    return exact,error


def dyadic_bands(delta, length, grid, coefficients, radius=5):
    weights,error=quantized_weights(coefficients)
    size=2*length+1
    phases=np.arange(grid//2+1,dtype=np.int64)
    real=np.zeros((len(phases),radius+1,size),dtype=np.int64)
    imag=np.zeros_like(real)
    for m in range(radius+1):
        ns=list(range(-radius,radius+1) if m else range(1,radius+1))
        columns=np.arange(-length,length-m+1,dtype=np.int64)
        c,s=phase_table(delta,phases,grid,columns,m,ns)
        vector=np.array([weights[m,n] for n in ns],dtype=np.int64)
        if m==0:
            real[:,0,:]=MATRIX_SCALE+2*(c@vector)
        else:
            real[:,m,:size-m]=c@vector
            imag[:,m,:size-m]=s@vector
    return real,imag,error


def cholesky_residual(real, imag, threshold, sign):
    bands=real.shape[1]
    size=real.shape[2]
    padded=real*sign
    target_imag=imag*sign
    diag_shift=(sign*threshold+RESIDUAL_PAD)*MATRIX_SCALE
    assert diag_shift.denominator==1
    shift = int(diag_shift)
    low = int(padded[:, 0, :].min()) - shift
    high = int(padded[:, 0, :].max()) - shift
    assert -(1 << 63) <= shift < 1 << 63
    assert -(1 << 63) < low <= high < 1 << 63
    padded[:, 0, :] -= shift
    approximate=(padded+1j*target_imag)/MATRIX_SCALE
    factor=np.stack([cholesky_banded(a,lower=True,check_finite=False) for a in approximate])
    assert np.isfinite(factor).all() and np.max(np.abs(factor))<4
    re=np.rint(factor.real*CHOLESKY_SCALE).astype(np.int64)
    im=np.rint(factor.imag*CHOLESKY_SCALE).astype(np.int64)
    max_factor=max(int(np.max(np.abs(re))),int(np.max(np.abs(im))))
    input_cap=max(int(np.max(np.abs(padded))),int(np.max(np.abs(target_imag))))
    component_cap=2*bands*max_factor**2+input_cap
    assert 2*component_cap < 1 << 63
    for m in range(bands):
        for u in range(bands-m):
            begin,end=u,size-m
            xr,xi=re[:,m+u,:end-begin],im[:,m+u,:end-begin]
            yr,yi=re[:,u,:end-begin],im[:,u,:end-begin]
            padded[:,m,begin:end]-=xr*yr+xi*yi
            target_imag[:,m,begin:end]-=xi*yr-xr*yi
    largest=int(np.max(np.abs(padded)+np.abs(target_imag)))
    return F((2*bands-1)*largest,MATRIX_SCALE)


def certified_reference(delta, length, grid, coefficients):
    real,imag,matrix_error=dyadic_bands(delta,length,grid,coefficients)
    approximate=(real+1j*imag)/MATRIX_SCALE
    edges=[eig_banded(a,lower=True,eigvals_only=True,check_finite=False) for a in approximate]
    lower=F(floor(min(row[0] for row in edges)*CHOLESKY_SCALE),CHOLESKY_SCALE)-2*RESIDUAL_PAD
    upper=F(ceil(max(row[-1] for row in edges)*CHOLESKY_SCALE),CHOLESKY_SCALE)+2*RESIDUAL_PAD
    for shift,sign in ((lower,1),(upper,-1)):
        error=cholesky_residual(real,imag,shift,sign)
        assert error+matrix_error<RESIDUAL_PAD,(str(delta),shift,float(error),float(matrix_error))
    return lower,upper

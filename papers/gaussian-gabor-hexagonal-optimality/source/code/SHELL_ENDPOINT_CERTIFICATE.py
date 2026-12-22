"""Exact rational arithmetic for the endpoint constants in LARGE_DENSITY_NL0.md.

Every exp call encloses a rational argument by a truncated positive Taylor sum
and a geometric bound for the remaining terms. The code samples no variable
density, shape or phase. The accompanying proof establishes the monotonicity
that makes these endpoint checks sufficient.
"""

from fractions import Fraction
import json


A0 = Fraction(29, 8)
D0 = Fraction(7, 12)
TAYLOR_TERMS = 56


def exp_bounds(x):
    """Return rational lower and upper bounds for exp(x)."""
    x = Fraction(x)
    if x < 0:
        lower, upper = exp_bounds(-x)
        return 1 / upper, 1 / lower

    total = term = Fraction(1)
    for degree in range(1, TAYLOR_TERMS + 1):
        term *= x / degree
        total += term

    first_tail = term * x / (TAYLOR_TERMS + 1)
    ratio = x / (TAYLOR_TERMS + 2)
    assert ratio < 1
    return total, total + first_tail / (1 - ratio)


def shell_series_majorant(r):
    """Upper bound for sum_{j>=7} 16 j r^j."""
    assert 0 <= r < 1
    return 112 * r**7 / (1 - r)**2


def enclose(sign, x):
    bounds = exp_bounds(x)
    return bounds[0 if sign == "lower" else 1]


def tests():
    exp_d_lo, exp_d_hi = exp_bounds(D0)
    w_lo, w_hi = exp_bounds(-A0)
    assert exp_d_hi < Fraction(9, 5)
    assert w_hi < Fraction(1, 37)
    assert enclose("lower", Fraction(81, 80)) > Fraction(11, 4)
    assert (1 + D0**2/2 + D0**4/24) > Fraction(145, 209) + Fraction(209, 435)
    assert Fraction(145, 209) + Fraction(209, 435) > Fraction(7, 6)
    assert Fraction(52, 5)**2 > 36 * 3
    assert (Fraction(52, 5) + Fraction(1, 100)) / (2 - 3 * Fraction(1, 37)) < Fraction(109, 20)
    assert Fraction(109, 20) / Fraction(199, 100) < Fraction(11, 4)

    q_contract_lo = 1 / exp_d_hi
    q_grow_lo = (3 * exp_d_lo + q_contract_lo) / 4
    q_slow_hi = (exp_d_hi + 3 / exp_d_lo) / 4
    gain_lower = (
        enclose("lower", A0 * (1 - exp_d_hi))
        + 2 * enclose("lower", A0 * (1 - q_slow_hi)) - 3
    ) / 3
    assert gain_lower > Fraction(1, 10)

    # The regular hexagonal remainder has 6 vectors at j=3 and 6 at j=4.
    # j=5,6 are empty. Use the 16j estimate for all j>=7.
    assert sum(
        6 * w_hi ** (j - 1) for j in (3, 4)
    ) + shell_series_majorant(w_hi) / w_hi < Fraction(1, 200)

    # For the deformation remainder, the phase-maximum at each orbit gives the bound.
    shell34 = sum(
        2 * (
            enclose("upper", A0 * (1 - j * q_contract_lo))
            + 2 * enclose("upper", A0 * (1 - j * q_grow_lo))
            - 3 * w_lo ** (j - 1)
        ) for j in (3, 4)
    )
    r = enclose("upper", -A0 * q_contract_lo)
    tail_upper = shell34 + enclose("upper", A0) * shell_series_majorant(r)
    assert tail_upper < Fraction(197, 1000)

    # This check is deliberately redundant with the final comparison in the proof.
    assert tail_upper < Fraction(199, 100) * gain_lower
    return {
        "arithmetic": "exact rational Taylor lower bounds with explicit geometric exp remainders",
        "a0": str(A0),
        "d0": str(D0),
        "series_degree": TAYLOR_TERMS,
        "first_gain_lower_display": float(gain_lower),
        "tail_change_upper_display": float(tail_upper),
        "rigorous_comparisons": ["P_min(a0,d0)>1/10", "normalized tail change<197/1000", "R/w<1/200"],
    }


if __name__ == "__main__":
    print(json.dumps(tests(), indent=2))

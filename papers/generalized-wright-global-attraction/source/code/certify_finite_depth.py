"""Outward-rounded arithmetic for the finite-depth trial profiles in AIM 322."""

from fractions import Fraction
from math import isqrt
import json

import numpy as np

from certify_tangent_coefficients import (
    CURRENT,
    DELAYED,
    INPUT,
    SCALE,
    Grid,
    Interval,
    critical_bounds,
    rows,
)


def constant(number, denominator=1):
    return Interval.rational(Fraction(number, denominator))


def stack(items):
    return Interval(np.stack([item.lo for item in items]), np.stack([item.hi for item in items]))


def square(value):
    lo = value.lo
    hi = value.hi
    if value.size_bound() ** 2 >= 1 << 62:
        raise ArithmeticError("Potential integer overflow in interval square")
    lower = np.where((lo <= 0) & (hi >= 0), 0, np.minimum(lo * lo, hi * hi))
    upper = np.maximum(lo * lo, hi * hi)
    return Interval(lower // SCALE, -(-upper // SCALE))


def reciprocal(value):
    if np.any(value.lo <= 0):
        raise ArithmeticError("Interval reciprocal requires positive lower endpoints")
    return Interval(SCALE**2 // value.hi, -(-SCALE**2 // value.lo))


def root(value):
    if np.any(value.lo < 0):
        raise ArithmeticError("Interval square root requires nonnegative lower endpoints")
    lo = np.fromiter((isqrt(int(v) * SCALE) for v in value.lo.flat), dtype=np.int64).reshape(value.lo.shape)
    hi = np.fromiter((isqrt(int(v) * SCALE) + 1 for v in value.hi.flat), dtype=np.int64).reshape(value.hi.shape)
    return Interval(lo, hi)


def from_zero(value):
    return Interval(np.minimum(0, value.lo), np.maximum(0, value.hi))


def hull(value, axis):
    return Interval(np.min(value.lo, axis=axis), np.max(value.hi, axis=axis))


def window_hull(value, left, right):
    """Enclose all cells with indices in the given inclusive index ranges."""
    ranks = np.array([int(width).bit_length() - 1 for width in right - left + 1])
    lo, hi = value.lo, value.hi
    lower, upper = np.empty_like(lo), np.empty_like(hi)
    for power in range(int(np.max(ranks)) + 1):
        if power:
            half = 1 << (power - 1)
            lo = np.minimum(lo[:, :-half], lo[:, half:])
            hi = np.maximum(hi[:, :-half], hi[:, half:])
        mask = ranks == power
        first, last = left[mask], right[mask] - (1 << power) + 1
        lower[:, mask] = np.minimum(lo[:, first], lo[:, last])
        upper[:, mask] = np.maximum(hi[:, first], hi[:, last])
    return Interval(lower, upper)


def moving_window(count, circle):
    """Indices for p in [s-.03(1-s),s+.03(1-s)] intersected with [0,1]."""
    denominator = 100 * count
    left_p = [max(0, 103 * k - 3 * count) for k in range(count)]
    right_p = [97 * (k + 1) + 3 * count for k in range(count)]
    if circle:
        def index(p):
            return min(count - 1, isqrt(count**2 * (denominator**2 - p*p) // denominator**2))
        return np.array([index(p) for p in right_p]), np.array([index(p) for p in left_p])
    return (np.array([min(count - 1, p // 100) for p in left_p]),
            np.array([min(count - 1, p // 100) for p in right_p]))


class Trial:
    def __init__(self, count):
        self.grid = Grid(count)
        one, two, three = map(constant, (1, 2, 3))
        self.radial = self.grid.x
        self.q = self.grid.q
        self.sign = Interval.exact(np.asarray(CURRENT)[:, None])
        generating = Interval.exact(np.asarray(DELAYED)[:, None])
        self.ht1 = generating * (two * self.radial - one)
        half = constant(1, 2)
        self.k = half * (one - two * self.q + three * square(self.q))
        circle_endpoints = [
            isqrt(SCALE**2 * (count**2 - index**2) // count**2)
            for index in range(count + 1)
        ]
        self.circle = Interval(np.array(circle_endpoints[1:]), np.array(circle_endpoints[:-1]) + 1)
        self.u = -constant(2, 5) * (
            self.sign * (two + three * self.radial)
            + generating * self.radial * (one + self.radial) * reciprocal(one + self.circle)
        )
        self.hd = stack([
            one - self.radial, constant(1, 5) + self.radial,
            one - self.radial, constant(1, 5) + self.radial,
        ])
        self.hn1 = rows([
            constant(-1), constant(-7, 5), constant(-1), constant(-7, 5),
        ])
        self.hn2 = rows([constant(0), constant(6, 25), constant(0), constant(6, 25)])
        self.ht2 = three * square(self.hd) + two * self.hn1 * self.hd + self.hn2
        self.dc1 = stack([
            constant(7, 5) + self.radial, constant(6, 5) + self.radial,
            constant(6, 5) - self.radial, one - self.radial,
        ])
        self.dc2 = stack([
            constant(6, 5) * (constant(1, 5) + self.radial),
            constant(1, 5) + self.radial,
            constant(1, 5) * (one - self.radial), constant(0) * self.radial,
        ])
        dn1 = rows([constant(-1, 5), constant(-2, 5), constant(-2), constant(-11, 5)])
        dn2 = rows([constant(0), constant(1, 25), constant(1), constant(6, 5)])
        self.d1 = self.dc1 + dn1
        self.d2 = self.dc1 * self.d1 - self.dc2 + dn2
        coupled_u = self.u[INPUT]
        first_cost = self.ht1 + self.q * coupled_u
        quadratic_source = self.ht2 + self.k * square(coupled_u) + self.ht1 * self.q * coupled_u
        self.v = self.grid.solve(
            self.grid.average(quadratic_source)
            - self.u * self.grid.compose_circle(first_cost)
            - self.d2
        )

    def weight(self, u, v, y):
        """Return first, second and divided third coefficients of D* c/v_raw."""
        one, two, three, four = map(constant, (1, 2, 3, 4))
        x = u + y * v
        theta = y * x
        p = one - two * self.q
        z = self.hd * y
        hr = (
            self.hd * square(self.hd) * (four - three * z)
            + self.hn1 * square(self.hd) * (three - two * z)
            + self.hn2 * self.hd * (two - z)
        ) * reciprocal(square(one - z))
        xi = from_zero(theta)
        dx = one - two * self.q * xi - p * square(xi)
        dx_inv = reciprocal(dx)
        dx_sqrt_inv = reciprocal(root(dx))
        sx = self.q + p * xi
        cube_derivative = (
            constant(9) * p * sx
            + constant(15) * sx * square(sx) * dx_inv
        ) * square(dx_inv) * dx_sqrt_inv
        sr = self.k * (two * u * v + y * square(v)) + constant(1, 6) * x * square(x) * cube_derivative
        dq = one - two * self.q * theta - p * square(theta)
        full_s = reciprocal(root(dq))
        s1 = self.q * u
        s2 = self.q * v + self.k * square(u)
        hpoly = one + self.ht1 * y + self.ht2 * square(y)
        remainder = hr * full_s + hpoly * sr + self.ht1 * s2 + self.ht2 * s1 + y * self.ht2 * s2
        return self.ht1 + s1, self.ht2 + s2 + self.ht1 * s1, remainder

    def smooth_cost_error(self, y):
        one, two = map(constant, (1, 2))
        f1, f2, rbase = self.weight(self.u[INPUT], self.v[INPUT], y)
        rd = (self.dc1 * self.d2 - self.dc2 * self.d1 - y * self.dc2 * self.d2) * reciprocal(
            one - y * self.dc1 + self.dc2 * square(y)
        )
        x = self.u + y * self.v
        moving_f2 = window_hull(f2, *moving_window(self.grid.count, circle=True))
        bulk = (one - y * x) * window_hull(
            self.grid.average(rbase), *moving_window(self.grid.count, circle=False),
        )
        # (1-p)|d(F_1(c(p)))/dp| <= 1, and |theta| <= 3/100.
        error1 = square(x) * constant(50, 97)
        return -bulk + self.v * self.grid.compose_circle(f1) + x * moving_f2 + rd + error1

    def gain_bounds(self, y, correction_constant):
        one, two, r = constant(1), constant(2), constant(6, 5)
        b = Interval.rational(*critical_bounds())
        f1, f2, rbase = self.weight(self.u, self.v, y)
        i0, iq = b - one, two * b - constant(3)
        i1 = r - b
        i2 = self.grid.area(f2)
        ir = self.grid.area(rbase)
        ratio = reciprocal(one - r * y)
        beta_plus_remainder = b * constant(1, 125) * reciprocal(one - constant(1, 5) * y)
        beta_minus_remainder = b * reciprocal(one - y)
        plus_quadratic_deficit = i2[1] + r * i1 + square(r) * i0
        minus_ratio_remainder = r * square(r) * ratio
        stage_two = (
            beta_plus_remainder - ratio * (r * plus_quadratic_deficit + ir[1]),
            beta_minus_remainder - minus_ratio_remainder - ir[2],
        )
        layer_amplitude = constant(3, 2)
        layer_length = constant(3)
        eta_coefficient = constant(7)
        gain_correction = correction_constant * (iq + eta_coefficient * y * i0) + (
            layer_amplitude * layer_length * y * (b - one + eta_coefficient * y * b)
        )
        # The clipped positive input differs only for t <= y, by at most (3/5)y^2.
        positive_cutoff = constant(3, 5)
        # The final cap segment contributes at most (3/4)y^3 when T <= 1+y.
        cap_tail = constant(3, 4)
        total_plus = stage_two[0] + ratio * (gain_correction + positive_cutoff) + cap_tail
        total_minus = stage_two[1] + gain_correction + cap_tail
        positive_coefficient = b * constant(1, 25) - plus_quadratic_deficit
        negative_coefficient = b - square(r) - i2[2]

        # Bounds for T_+ <= 1+y and T_- <= 1+y, factored by y.
        f2_hull = hull(f2 + y * rbase, axis=1)
        positive_density = (one - constant(1, 5) * y) * ratio
        negative_density = one - y
        t1 = constant(4, 5) - b
        time_plus = constant(4, 5) * reciprocal(b) + y * (
            r * ratio + (one + y * r * ratio) * t1 * reciprocal(b) + positive_density * f2_hull[1]
        )
        time_minus = -constant(4, 5) * reciprocal(b) + y * (
            t1 * reciprocal(b) + negative_density * f2_hull[2]
        )
        return [total_plus, total_minus], [positive_coefficient, negative_coefficient], [time_plus, time_minus]


def report(count=4096):
    trial = Trial(count)
    y = Interval.rational(Fraction(0), Fraction(1, 100))
    cost = hull(trial.smooth_cost_error(y), axis=1)
    gains, quadratics, time = trial.gain_bounds(y, constant(100))
    if trial.v.size_bound() > 6 * SCALE:
        raise ArithmeticError("Second-order profiles exceeded the monotonicity bound")
    if int(np.max(cost.hi)) > 14 * SCALE:
        raise ArithmeticError("The smooth normalized cost error exceeded 14 times depth cubed")
    if any(Fraction(int(value.hi), SCALE) >= -Fraction(17, 50) for value in quadratics):
        raise ArithmeticError("The trial quadratic margins were not verified")
    if any(int(value.hi) >= 20 * SCALE for value in gains):
        raise ArithmeticError("The gain remainder exceeded 20 times depth cubed")
    if any(int(value.hi) >= SCALE for value in time):
        raise ArithmeticError("The unit-time cutoff bound was not verified")
    return {
        "radial_cells": count,
        "fixed_point_iterations": 26,
        "depth_interval": ["0", "1/100"],
        "profile_v_absolute_bounds": [str(Fraction(trial.v[i].size_bound(), SCALE)) for i in range(4)],
        "smooth_cost_error_cubic_enclosures": [cost[i].scalar_record() for i in range(4)],
        "gain_quadratic_enclosures": [v.scalar_record() for v in quadratics],
        "gain_upper_remainder_cubic_enclosures": [v.scalar_record() for v in gains],
        "hitting_time_excess_per_depth_enclosures": [v.scalar_record() for v in time],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))

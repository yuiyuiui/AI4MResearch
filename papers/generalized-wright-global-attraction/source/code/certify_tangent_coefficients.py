"""Exact interval enclosures of the formal arc-correction coefficients."""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
import json

import numpy as np


SCALE = 1 << 24
INPUT = [2, 0, 3, 1]
CURRENT = [1, 1, -1, -1]
DELAYED = [-1, 1, -1, 1]


def floor(value):
    return value.numerator // value.denominator


def ceil(value):
    return -floor(-value)


@dataclass
class Interval:
    lo: np.ndarray
    hi: np.ndarray

    @classmethod
    def exact(cls, values):
        values = np.asarray(values, dtype=np.int64) * SCALE
        return cls(values, values)

    @classmethod
    def rational(cls, lower, upper=None):
        upper = lower if upper is None else upper
        return cls(np.asarray(floor(SCALE * lower)), np.asarray(ceil(SCALE * upper)))

    def __add__(self, right):
        if self.size_bound() + right.size_bound() >= 1 << 62:
            raise ArithmeticError("Potential integer overflow in interval sum")
        return Interval(self.lo + right.lo, self.hi + right.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, right):
        return self + (-right)

    def __mul__(self, right):
        if self.size_bound() * right.size_bound() >= 1 << 62:
            raise ArithmeticError("Potential integer overflow in interval product")
        products = [self.lo * right.lo, self.lo * right.hi, self.hi * right.lo, self.hi * right.hi]
        return Interval(np.minimum.reduce(products) // SCALE, -(-np.maximum.reduce(products) // SCALE))

    def __getitem__(self, key):
        return Interval(self.lo[key], self.hi[key])

    def size_bound(self):
        return max(int(np.max(np.abs(self.lo))), int(np.max(np.abs(self.hi))))

    def scalar_record(self):
        return [str(Fraction(int(self.lo), SCALE)), str(Fraction(int(self.hi), SCALE))]


def rows(entries):
    return Interval(np.array([x.lo for x in entries], dtype=np.int64)[:, None],
                    np.array([x.hi for x in entries], dtype=np.int64)[:, None])


def atan_bounds(inverse):
    terms = [Fraction((-1)**k, (2*k + 1) * inverse**(2*k + 1)) for k in range(12)]
    return sum(terms), sum(terms) + Fraction(1, 25 * inverse**25)


def critical_bounds():
    lo5, hi5 = atan_bounds(5)
    lo239, hi239 = atan_bounds(239)
    return 8 * lo5 - 2 * hi239, 8 * hi5 - 2 * lo239


class Grid:
    def __init__(self, count):
        self.count = count
        cell = np.arange(count, dtype=np.int64)
        self.x = Interval(SCALE * cell // count, -(-SCALE * (cell + 1) // count))
        self.q = Interval(SCALE * cell // (count + cell),
                          -(-SCALE * (cell + 1) // (count + cell + 1)))
        points = np.array([min(count - 1, isqrt(count**2 - i**2)) for i in range(count + 1)])
        self.left, self.right = points[1:], points[:-1]
        ranks = [int(width).bit_length() - 1 for width in self.right - self.left + 1]
        self.blocks = []
        for power in range(max(ranks) + 1):
            mask = np.asarray(ranks) == power
            self.blocks.append((mask, self.left[mask], self.right[mask] - (1 << power) + 1))
        gain_lo = [isqrt(SCALE**2 * (count - i - 1) // (count + i + 1)) for i in range(count)]
        gain_hi = [isqrt(SCALE**2 * (count - i) // (count + i)) + 1 for i in range(count)]
        self.gain_weight = Interval(np.array(gain_lo, dtype=np.int64), np.array(gain_hi, dtype=np.int64))

    def compose_circle(self, value):
        lower, upper = value.lo, value.hi
        out_lower, out_upper = np.empty_like(lower), np.empty_like(upper)
        for power, (mask, from_left, from_right) in enumerate(self.blocks):
            if power:
                half = 1 << (power - 1)
                lower = np.minimum(lower[:, :-half], lower[:, half:])
                upper = np.maximum(upper[:, :-half], upper[:, half:])
            out_lower[:, mask] = np.minimum(lower[:, from_left], lower[:, from_right])
            out_upper[:, mask] = np.maximum(upper[:, from_left], upper[:, from_right])
        return Interval(out_lower, out_upper)

    def average(self, value):
        value = self.compose_circle(value)
        if value.size_bound() * self.count >= 1 << 62:
            raise ArithmeticError("Potential integer overflow in interval sum")
        lengths = np.arange(self.count, 0, -1, dtype=np.int64)
        left_lo = np.cumsum(value.lo[:, ::-1], axis=1)[:, ::-1] // lengths
        left_hi = -(-np.cumsum(value.hi[:, ::-1], axis=1)[:, ::-1] // lengths)
        right_lo = np.concatenate((left_lo[:, 1:], value.lo[:, -1:]), axis=1)
        right_hi = np.concatenate((left_hi[:, 1:], value.hi[:, -1:]), axis=1)
        return Interval(np.minimum(left_lo, right_lo), np.maximum(left_hi, right_hi))

    def area(self, value):
        weighted = self.gain_weight * value
        if weighted.size_bound() * self.count >= 1 << 62:
            raise ArithmeticError("Potential integer overflow in gain sum")
        return Interval(np.sum(weighted.lo, axis=1) // self.count,
                        -(-np.sum(weighted.hi, axis=1) // self.count))

    def solve(self, source):
        cap = 2 * source.size_bound()
        profiles = Interval(np.full_like(source.lo, -cap), np.full_like(source.hi, cap))
        for _ in range(26):
            profiles = source + self.average(self.q * profiles[INPUT])
        return profiles

    def first_order(self, ratio):
        one, two = map(Interval.exact, (1, 2))
        d1 = rows([ratio, two - ratio, ratio - two, -ratio])
        tau = Interval.exact(np.array(CURRENT)[:, None])
        sigma = Interval.exact(np.array(DELAYED)[:, None])
        h1 = sigma * (two * self.x - one)
        source = self.average(h1) - d1 - tau * self.x
        u = self.solve(source)
        return u, d1, h1, self.area(h1 + self.q * u)

    def quadratic_gains(self, ratio, critical, ratio_quadratic=Fraction(0)):
        u, d1, h1, first = self.first_order(ratio)
        one, two, three = map(Interval.exact, (1, 2, 3))
        half = Interval.rational(Fraction(1, 2))
        tau = Interval.exact(np.array(CURRENT)[:, None])
        plus_current = rows([ratio, ratio, Interval.exact(0), Interval.exact(0)])
        plus_delayed = rows([Interval.exact(0), ratio, Interval.exact(0), ratio])
        r2 = ratio * ratio
        correction = Interval.rational(ratio_quadratic)
        d2 = rows([correction, r2 - ratio + two - correction,
                   two - three * ratio + correction, r2 - correction])
        h2 = plus_delayed * (two * self.x - one) + (one - self.x) * (one - three * self.x)
        distance2 = d2 + plus_current * self.x + d1 * tau * self.x - self.x * (one - self.x)
        square_factor = half * (one - two * self.q + three * self.q * self.q)
        input_u = u[INPUT]
        source = (self.average(h2 + square_factor * input_u * input_u + h1 * self.q * input_u)
                  - u * self.compose_circle(h1 + self.q * input_u) - distance2)
        v = self.solve(source)
        second = self.area(h2 + self.q * v + square_factor * u * u + h1 * self.q * u)
        positive = correction + critical * (one - two * ratio) - ratio * first[1] - second[1]
        negative = -correction + critical - second[2]
        maxima = [str(Fraction(v[i].size_bound(), SCALE)) for i in range(4)]
        return positive, negative, maxima


def main():
    count = 4096
    grid = Grid(count)
    critical_lo, critical_hi = critical_bounds()
    assert critical_hi < Fraction(157079633, 100000000)
    critical = Interval.rational(critical_lo, critical_hi)
    left, right = Fraction(119, 100), Fraction(121, 100)
    check = []
    for endpoint in (left, right):
        ratio = Interval.rational(endpoint)
        _, _, _, gain = grid.first_order(ratio)
        check.append(ratio - critical - gain[1])
    if not (check[0].hi < 0 < check[1].lo):
        raise ArithmeticError("The affine balance was not bracketed")
    positive, negative, _ = grid.quadratic_gains(Interval.rational(left, right), critical)
    second = positive + negative
    if second.hi >= 0:
        raise ArithmeticError("The quadratic sign was not certified")
    _, _, _, first_zero = grid.first_order(Interval.exact(0))
    _, _, _, first_one = grid.first_order(Interval.exact(1))
    balance_slope = Interval.exact(1) + first_zero[1] - first_one[1]
    trial = Interval.rational(Fraction(6, 5))
    positive, negative, _ = grid.quadratic_gains(trial, critical)
    shift = Interval.rational(Fraction(36, 25)) * balance_slope
    pair = positive + shift, negative - shift
    if max(gain.hi for gain in pair) >= 0:
        raise ArithmeticError("The individual quadratic signs were not certified")
    both_positive, both_negative, profile_maxima = grid.quadratic_gains(trial, critical, Fraction(36, 25))
    for shifted, direct in zip(pair, (both_positive, both_negative)):
        if max(shifted.lo, direct.lo) > min(shifted.hi, direct.hi) or direct.hi >= 0:
            raise ArithmeticError("The individual quadratic calculations disagree")
    print(json.dumps({
        "scope": "Formal continuum coefficients; uniform nonlinear remainder separate",
        "mesh_cells": count,
        "rounding_bits": SCALE.bit_length() - 1,
        "profile_iterations": 26,
        "ratio_derivative_bracket": [str(left), str(right)],
        "affine_balance_at_left": check[0].scalar_record(),
        "affine_balance_at_right": check[1].scalar_record(),
        "quadratic_sum_bracket": second.scalar_record(),
        "trial_ratio_linear_coefficient": "6/5",
        "trial_ratio_quadratic_coefficient": "36/25",
        "trial_positive_gain_quadratic_coefficient": pair[0].scalar_record(),
        "trial_negative_gain_quadratic_coefficient": pair[1].scalar_record(),
        "trial_positive_gain_quadratic_direct": both_positive.scalar_record(),
        "trial_negative_gain_quadratic_direct": both_negative.scalar_record(),
        "trial_second_order_profile_absolute_upper_bounds": profile_maxima,
        "critical_slope_bracket": critical.scalar_record(),
    }, indent=2))


if __name__ == "__main__":
    main()

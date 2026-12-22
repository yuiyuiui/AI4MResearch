"""Exact rational upper integration and dyadic subdivision for the 38/25 test."""

from fractions import Fraction
from functools import cache
from math import isqrt


A = Fraction(38, 25)
Y_LO = Fraction(4, 125)
Y_HI = Fraction(33, 50)
GRID_BITS = 40
SCALE = 1 << GRID_BITS
N = 128
MAX_DEPTH = 22
MAX_INTERVALS = 20_000


def ceil_scaled(value):
    return -((-value.numerator * SCALE) // value.denominator)


def round_up(value):
    return Fraction(ceil_scaled(value), SCALE)


def sqrt_lower(value):
    scaled_floor = value.numerator * SCALE * SCALE // value.denominator
    return Fraction(isqrt(scaled_floor), SCALE)


def trapezoid_upper(sample, length, curvature_bound):
    values = [ceil_scaled(sample(length * index / N)) for index in range(N + 1)]
    weighted_sum = values[0] + 2 * sum(values[1:-1]) + values[-1]
    trapezoid = length * Fraction(weighted_sum, 2 * N * SCALE)
    error_bound = curvature_bound * length**3 / (12 * N**2)
    return trapezoid + error_bound


def truncated_linear_upper(cap, speed, sign):
    time = min(Fraction(1), cap / speed)
    minimum_denominator = min(Fraction(1), 1 + sign * cap)

    def sample(point):
        state = point * speed
        return state / (1 + sign * state)

    curvature_bound = 2 * speed**2 / minimum_denominator**3
    integral = trapezoid_upper(sample, time, curvature_bound)
    return integral + (1 - time) * cap / (1 + sign * cap)


def curved_ramp_upper(cap, speed, acceleration, sign):
    turning_level = max(Fraction(0), cap - speed**2 / (2 * acceleration))
    turning_time = turning_level / speed
    stop_time_lower = turning_time + sqrt_lower(2 * (cap - turning_level) / acceleration)
    minimum_denominator = min(Fraction(1), 1 + sign * cap)

    def sample(point):
        if point <= turning_time:
            state = speed * point
        else:
            remaining = max(Fraction(0), stop_time_lower - point)
            state = cap - acceleration * remaining**2 / 2
        return state / (1 + sign * state)

    curvature_bound = acceleration / minimum_denominator**2 + 2 * speed**2 / minimum_denominator**3
    return trapezoid_upper(sample, Fraction(1), curvature_bound)


@cache
def bounds(y):
    positive_speed = A * y / (1 - y)
    maximum = round_up(A * truncated_linear_upper(y, positive_speed, -1))
    negative_speed = A * maximum / (1 + maximum)
    positive_monotone = round_up(A * curved_ramp_upper(maximum, negative_speed, A * positive_speed, 1))

    for _ in range(8):
        acceleration = A * negative_speed / (1 - y)**2
        refined = round_up(A * curved_ramp_upper(y, positive_speed, acceleration, -1))
        maximum = min(maximum, refined)
        negative_speed = A * maximum / (1 + maximum)
    negative_monotone = round_up(A * truncated_linear_upper(maximum, negative_speed, 1))
    return positive_monotone, negative_monotone


def certify():
    intervals = [(Y_LO, Y_HI, 0)]
    examined = 0
    accepted = 0
    smallest_gap = None
    max_depth_used = 0
    while intervals:
        lower, upper, depth = intervals.pop()
        examined += 1
        if examined > MAX_INTERVALS:
            raise ArithmeticError("Interval count exceeded the authorized bound")
        gap = lower - max(bounds(upper))
        if gap > 0:
            accepted += 1
            max_depth_used = max(depth, max_depth_used)
            smallest_gap = gap if smallest_gap is None else min(gap, smallest_gap)
            continue
        if depth == MAX_DEPTH:
            raise ArithmeticError(f"Uncertified interval at depth {depth}: [{lower}, {upper}]")
        middle = (lower + upper) / 2
        intervals.append((middle, upper, depth + 1))
        intervals.append((lower, middle, depth + 1))

    return {
        "slope_upper_bound": str(A),
        "amplitude_lower_endpoint": str(Y_LO),
        "amplitude_upper_endpoint": str(Y_HI),
        "quadrature_subintervals_per_ramp": N,
        "rounding_grid_bits": GRID_BITS,
        "examined": examined,
        "verified_leaf_intervals": accepted,
        "max_depth_used": max_depth_used,
        "smallest_certified_gap": str(smallest_gap),
        "distinct_upper_endpoints": bounds.cache_info().currsize,
    }


if __name__ == "__main__":
    import json

    print(json.dumps(certify(), indent=2))

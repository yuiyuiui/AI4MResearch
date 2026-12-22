"""Conservative signed excursion bounds using fixed-point integer arc profiles."""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache
import argparse
import json
import time

import numpy as np

from certify_extremal_ramps import curved_ramp_upper, round_up, truncated_linear_upper


SCALE = 1 << 40


def floor(value):
    return value.numerator // value.denominator


def ceil(value):
    return -floor(-value)


@dataclass
class Side:
    rate: Fraction
    cap: Fraction
    sign: int
    coefficient: Fraction
    step: Fraction
    denominators: list
    radial_numerator: Fraction
    distances: np.ndarray
    derivative_numerator: Fraction
    time_numerator: Fraction
    full_heights: list

    @classmethod
    def build(cls, rate, cap, sign, curvature, count, arc_scale):
        coefficient = sign * curvature
        curvature_at_cap = coefficient * cap
        u, v = curvature_at_cap.numerator, curvature_at_cap.denominator
        # The i-th radial bin starts at cap * v * i / denominators[i].
        denominators = [count * (v + u) - u * index for index in range(count + 1)]
        step = rate * cap / ((1 + curvature_at_cap) * count)
        radial_numerator = cap * v
        distance_base = 8 * arc_scale * cap * (v + u)
        n, d = distance_base.numerator, distance_base.denominator
        distances = np.array([
            -(-n * (count - index) // (d * denominator))
            for index, denominator in enumerate(denominators[:-1])
        ], dtype=np.int64)
        derivative_numerator = arc_scale * rate * radial_numerator**2
        time_numerator = SCALE * radial_numerator * count * (v + u)
        if sign == -1:
            scaled_half_step = SCALE * step / 2
            n, d = scaled_half_step.numerator, scaled_half_step.denominator
            full_heights = [-(-n * (2 * index + 1) // d) for index in range(count)]
        else:
            scaled_midpoint = SCALE * rate * radial_numerator
            n, d = scaled_midpoint.numerator, scaled_midpoint.denominator
            full_heights = []
            for index, (left, right) in enumerate(zip(denominators, denominators[1:])):
                midpoint_terms = index * right + (index + 1) * left
                full_heights.append(-(-n * midpoint_terms // (d * (2 * left * right + u * midpoint_terms))))
        return cls(rate, cap, sign, coefficient, step, denominators, radial_numerator,
                   distances, derivative_numerator, time_numerator, full_heights)

    def level(self, state):
        return self.rate * state / (1 + self.coefficient * state)

    def state(self, index):
        return self.radial_numerator * index / self.denominators[index]

    def arc_weights(self, profile_step):
        scaled = self.derivative_numerator / profile_step
        n, d = scaled.numerator, scaled.denominator
        terms = self.denominators[:-1] if self.sign == 1 else self.denominators[1:]
        return np.array([n // (d * value**2) for value in terms], dtype=np.int64)

    def travel_time(self, velocity, profile_step):
        scaled = self.time_numerator / profile_step
        n, d = scaled.numerator, scaled.denominator
        durations = [n // (d * left * right * int(k))
                     for left, right, k in zip(self.denominators, self.denominators[1:], velocity)]
        if min(durations) <= 0:
            raise ArithmeticError("Profile time grid exhausted")
        return durations

    def upper_gain(self, velocity, profile_step):
        time_cells = self.travel_time(velocity, profile_step)
        remaining = SCALE
        score = 0
        for index, cell in enumerate(time_cells):
            if remaining >= cell:
                score += cell * self.full_heights[index]
                remaining -= cell
                if not remaining:
                    break
                continue
            start, end = self.state(index), self.state(index + 1)
            end = start + (end - start) * Fraction(remaining, cell)
            if self.sign == -1:
                height = (self.level(start) + self.level(end)) / 2
            else:
                height = self.level((start + end) / 2)
            score += remaining * ceil(SCALE * height)
            remaining = 0
            break
        score += remaining * ceil(SCALE * self.level(self.cap))
        return Fraction(score, SCALE**2)


@cache
def negative_index_grid(count):
    start = np.arange(count + 1, dtype=np.int64)[None, :]
    width = np.arange(count + 1, dtype=np.int64)[:, None]
    end = start + width
    valid = end <= count
    segments = end < count
    return start, np.minimum(end, count), valid, segments


def arc_costs(base_weights, speeds, sign, shifted_cost):
    """Return lower bounds in units of 1/(8*SCALE) for all speed levels."""
    count = len(speeds)
    weights = base_weights // speeds
    largest_weight = int(weights.max())
    if 64 * (count + 1)**2 * largest_weight >= 1 << 62:
        raise ArithmeticError("Potential 64-bit accumulator overflow")
    if sign == -1 and not shifted_cost:
        weights = np.minimum.accumulate(weights[::-1])[::-1]
    cumulative = np.concatenate(([0], np.cumsum(weights)))
    weighted = np.concatenate(([0], np.cumsum(weights * (2 * np.arange(count) + 1))))
    if sign == 1 or not shifted_cost:
        return 4 * weighted

    starts, ends, valid, segments = negative_index_grid(count)
    endpoints = 4 * (weighted[ends] - weighted[starts]
                     - 2 * starts * (cumulative[ends] - cumulative[starts]))
    weights = np.concatenate((weights, [0]))
    curvature_loss = np.maximum(0, weights[starts] - weights[ends])
    # Each interior minimizer lies between consecutive level-grid endpoints.
    segment_bound = np.minimum(endpoints[:, :-1], endpoints[:, 1:]) - curvature_loss[:, :-1]
    large = 1 << 62
    value = np.minimum(np.min(np.where(valid, endpoints, large), axis=1),
                       np.min(np.where(segments[:, :-1], segment_bound, large), axis=1))
    return np.maximum.accumulate(np.maximum(0, value))


def profiles(rate, maximum, depth, count, steps,
             positive_curvature=Fraction(1), negative_curvature=Fraction(1), shifted_cost=False,
             arc_scale=SCALE):
    positive = Side.build(rate, maximum, 1, positive_curvature, count, arc_scale)
    negative = Side.build(rate, depth, -1, negative_curvature, count, arc_scale)
    pp, pn, np_, nn = (np.full(count, count, dtype=np.int64) for _ in range(4))
    pp_arc = positive.arc_weights(negative.step)
    pn_arc = positive.arc_weights(positive.step)
    np_arc = negative.arc_weights(negative.step)
    nn_arc = negative.arc_weights(positive.step)
    for _ in range(steps):
        next_pp = np.searchsorted(arc_costs(np_arc, np_, -1, shifted_cost), positive.distances, side="right")
        next_pn = np.searchsorted(arc_costs(pp_arc, pp, 1, shifted_cost), positive.distances, side="right")
        next_np = np.searchsorted(arc_costs(nn_arc, nn, -1, shifted_cost), negative.distances, side="right")
        next_nn = np.searchsorted(arc_costs(pn_arc, pn, 1, shifted_cost), negative.distances, side="right")
        old = (pp, pn, np_, nn)
        pp, pn, np_, nn = tuple(np.minimum(previous, updated)
                                for previous, updated in zip(old, (next_pp, next_pn, next_np, next_nn)))
        if all(np.array_equal(previous, updated) for previous, updated in zip(old, (pp, pn, np_, nn))):
            break
    return positive, negative, pp, pn, np_, nn


def initial_maximum(rate, lower, upper):
    # Compare the scaled equation y=x/depth on a fixed unit negative side.
    # The integration routine uses the physical scale of the upper endpoint.
    depth = upper
    positive_speed = rate * depth / (1 - depth)
    maximum = round_up(rate * truncated_linear_upper(depth, positive_speed, -1) / depth)
    for _ in range(8):
        negative_speed = rate * maximum / (1 + lower * maximum)
        acceleration = depth * rate * negative_speed / (1 - depth)**2
        refined = round_up(rate * curved_ramp_upper(depth, positive_speed, acceleration, -1) / depth)
        if refined >= maximum:
            break
        maximum = refined
    return maximum


def upper_negative_excursion(rate, lower, upper, count, steps, refinements, shifted_cost,
                             short_circuit=True, arc_scale=SCALE):
    maximum = initial_maximum(rate, lower, upper)
    for iteration in range(refinements + 1):
        positive, negative, _, pn, np_, _ = profiles(rate, maximum, Fraction(1),
                                                     count, steps, lower, upper, shifted_cost, arc_scale)
        negative_excursion_bound = positive.upper_gain(pn, positive.step)
        if short_circuit and negative_excursion_bound < 1:
            break
        refined = round_up(negative.upper_gain(np_, negative.step))
        if refined >= maximum or iteration == refinements:
            break
        maximum = refined
    return negative_excursion_bound, maximum, iteration + 1


def certify(rate, lo, hi, count, steps, refinements, shifted_cost, arc_scale, max_seconds, max_depth,
            max_intervals):
    started = time.monotonic()
    intervals = [(lo, hi, 0)]
    examined = accepted = deepest = 0
    smallest_gap = None
    while intervals:
        if time.monotonic() - started > max_seconds or examined >= max_intervals:
            raise TimeoutError(f"Budget exhausted after {examined} intervals, {accepted} passed")
        lower, upper, depth = intervals.pop()
        bound, _, _ = upper_negative_excursion(rate, lower, upper, count, steps, refinements,
                                                shifted_cost, arc_scale=arc_scale)
        gap = 1 - bound
        examined += 1
        if gap > 0:
            accepted += 1
            deepest = max(depth, deepest)
            smallest_gap = gap if smallest_gap is None else min(gap, smallest_gap)
            continue
        if depth == max_depth:
            raise ArithmeticError(f"Uncertified interval at depth {depth}: [{lower}, {upper}], gap={gap}")
        middle = (lower + upper) / 2
        intervals.extend(((middle, upper, depth + 1), (lower, middle, depth + 1)))
    return {
        "slope_upper_bound": str(rate),
        "amplitude_lower_endpoint": str(lo),
        "amplitude_upper_endpoint": str(hi),
        "grid": count,
        "profile_steps": steps,
        "excursion_refinements": refinements,
        "negative_arc_bound": "shift-grid" if shifted_cost else "suffix-minimum",
        "arc_grid_bits": arc_scale.bit_length() - 1,
        "examined": examined,
        "verified_leaf_intervals": accepted,
        "max_depth_used": deepest,
        "smallest_certified_gap": str(smallest_gap),
        "wall_seconds": time.monotonic() - started,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rate", type=Fraction, required=True)
    parser.add_argument("--lo", type=Fraction)
    parser.add_argument("--hi", type=Fraction)
    parser.add_argument("--probe", type=Fraction, nargs="+")
    parser.add_argument("--count", type=int, default=96)
    parser.add_argument("--steps", type=int, default=16)
    parser.add_argument("--refinements", type=int, default=8)
    parser.add_argument("--shifted-cost", action="store_true")
    parser.add_argument("--arc-grid-bits", type=int, default=40)
    parser.add_argument("--max-seconds", type=float, default=120)
    parser.add_argument("--max-depth", type=int, default=24)
    parser.add_argument("--max-intervals", type=int, default=12_000)
    args = parser.parse_args()
    max_grid = 1024 if args.shifted_cost else 32768
    if not (0 < args.rate <= 2 and 2 <= args.count <= max_grid and args.steps > 0 and args.refinements >= 0):
        parser.error("Parameters outside the supported proof-kernel range")
    if not 36 <= args.arc_grid_bits <= 48:
        parser.error("Arc precision outside the supported proof-kernel range")
    arc_scale = 1 << args.arc_grid_bits
    if args.probe:
        for depth in args.probe:
            if not 0 < depth < 1:
                parser.error("Depth outside (0,1)")
            gain, maximum, refinements = upper_negative_excursion(
                args.rate, depth, depth, args.count, args.steps, args.refinements, args.shifted_cost,
                short_circuit=False, arc_scale=arc_scale)
            print(str(depth), float(1 - gain), float(maximum), refinements, flush=True)
        return
    if args.lo is None or args.hi is None or not 0 <= args.lo < args.hi < 1:
        parser.error("Supply a valid depth interval or --probe")
    result = certify(args.rate, args.lo, args.hi, args.count, args.steps, args.refinements,
                     args.shifted_cost, arc_scale, args.max_seconds, args.max_depth, args.max_intervals)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

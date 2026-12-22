"""Exact two-gain checks at a single transported amplitude ratio."""

import argparse
from fractions import Fraction
import json
import time

from certify_arc_profiles import profiles


RATE = Fraction(157079633, 100000000)
COUNT = 32768
PROFILE_STEPS = 60
ARC_BITS = 48


def trial_ratio(depth):
    return 1 + Fraction(6, 5) * depth + Fraction(36, 25) * depth**2


def box_gaps(lower, upper):
    maximum = trial_ratio((lower + upper) / 2)
    negative_cap = RATE / (1 - upper)
    if lower * negative_cap >= Fraction(1, 3) or negative_cap >= 3 * maximum:
        raise ArithmeticError("Amplitude box exceeds the trial-ratio comparison domain")
    positive, negative, _, pn, np_, _ = profiles(RATE, maximum, Fraction(1), COUNT,
                                                 PROFILE_STEPS, lower, upper,
                                                 arc_scale=1 << ARC_BITS)
    return (1 - positive.upper_gain(pn, positive.step),
            maximum - negative.upper_gain(np_, negative.step))


def certify(lo, hi, max_seconds):
    started = time.monotonic()
    boxes = [(lo, hi, 0)]
    examined = accepted = largest_depth = 0
    weakest = None
    while boxes:
        if time.monotonic() - started > max_seconds or examined >= 20_000:
            raise TimeoutError(f"Trial-ratio cover stopped after {examined} boxes, {accepted} covered")
        lower, upper, depth = boxes.pop()
        gap = min(box_gaps(lower, upper))
        examined += 1
        if gap > 0:
            accepted += 1
            largest_depth = max(largest_depth, depth)
            weakest = gap if weakest is None else min(weakest, gap)
            continue
        if depth >= 26:
            raise ArithmeticError(f"Uncovered trial-ratio box [{lower}, {upper}], gap={gap}")
        middle = (lower + upper) / 2
        boxes.extend(((middle, upper, depth + 1), (lower, middle, depth + 1)))
    return {
        "slope_upper_bound": str(RATE),
        "amplitude_lower_endpoint": str(lo),
        "amplitude_upper_endpoint": str(hi),
        "grid": COUNT,
        "profile_steps": PROFILE_STEPS,
        "arc_grid_bits": ARC_BITS,
        "examined": examined,
        "verified_leaf_intervals": accepted,
        "max_depth_used": largest_depth,
        "smallest_certified_gap": str(weakest),
        "wall_seconds": time.monotonic() - started,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lo", type=Fraction)
    parser.add_argument("--hi", type=Fraction)
    parser.add_argument("--probe", type=Fraction, nargs="+")
    parser.add_argument("--max-seconds", type=float, default=120.0)
    args = parser.parse_args()
    if args.probe:
        for depth in args.probe:
            if not 0 < depth < 1:
                parser.error("Depth outside (0,1)")
            print(str(depth), *(float(x) for x in box_gaps(depth, depth)), flush=True)
        return
    if args.lo is None or args.hi is None or not 0 < args.lo < args.hi < 1:
        parser.error("Supply a valid depth interval or --probe")
    print(json.dumps(certify(args.lo, args.hi, args.max_seconds), indent=2))


if __name__ == "__main__":
    main()

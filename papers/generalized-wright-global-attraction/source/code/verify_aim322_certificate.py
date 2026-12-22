"""Replay the exact finite-depth and outer-cover calculations for AIM 322."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json

from certify_arc_profiles import certify as certify_arcs
from certify_finite_depth import report
from certify_tangent_coefficients import critical_bounds
from certify_trial_ratio import certify as certify_ratio


RATE = Fraction(157079633, 100000000)
OUTER_CUTS = [Fraction(e) for e in ("1/100", "3/200", "1/50", "1/25", "3/50", "7/10")]


def run_outer(record):
    lo, hi = [Fraction(record[key]) for key in ("amplitude_lower_endpoint", "amplitude_upper_endpoint")]
    if record.get("program") == "certify_trial_ratio.py":
        result = certify_ratio(lo, hi, 720)
    else:
        result = certify_arcs(
            RATE, lo, hi, record["grid"], record["profile_steps"], record["excursion_refinements"],
            False, 1 << record["arc_grid_bits"], 720, 26, 20_000,
        )
    for key, value in result.items():
        if key in record and key != "wall_seconds" and record[key] != value:
            raise ArithmeticError(f"Replay mismatch for [{lo},{hi}] field {key}")
    if Fraction(result["smallest_certified_gap"]) <= 0:
        raise ArithmeticError(f"Nonpositive exact margin on [{lo},{hi}]")
    print(json.dumps(result, sort_keys=True), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=("all", "local", "outer-low", "outer-high"), default="all")
    part = parser.parse_args().part
    _, critical_upper = critical_bounds()
    if not (critical_upper < RATE and RATE**2 / (2 + RATE) < OUTER_CUTS[-1]):
        raise ArithmeticError("The outer certificate does not cover the physical slope and depth bounds")
    if part in ("all", "local"):
        print(json.dumps(report(), sort_keys=True), flush=True)
    if part == "local":
        return
    records = json.loads(Path(__file__).with_name("ARC_CERTIFICATES.json").read_text())["runs"]
    partitions = dict(zip(zip(OUTER_CUTS, OUTER_CUTS[1:]), (None,) * (len(OUTER_CUTS) - 1)))
    for record in records:
        if Fraction(record["slope_upper_bound"]) != RATE:
            continue
        bounds = tuple(Fraction(record[field])
                       for field in ("amplitude_lower_endpoint", "amplitude_upper_endpoint"))
        if bounds in partitions:
            if partitions[bounds] is not None:
                raise ArithmeticError(f"Ambiguous exact certificate for {bounds}")
            partitions[bounds] = record
    if any(record is None for record in partitions.values()):
        raise ArithmeticError("Outer exact interval cover is incomplete")
    for bounds, record in partitions.items():
        if part == "outer-low" and bounds[0] >= Fraction(1, 50):
            continue
        if part == "outer-high" and bounds[0] < Fraction(1, 50):
            continue
        run_outer(record)


if __name__ == "__main__":
    main()

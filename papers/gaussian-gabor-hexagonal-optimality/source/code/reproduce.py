"""Reproduce the interval certificates in the Gaussian Gabor lattice proof."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import sys

from MID_FIBER_INTERVAL import Interval, PI, SQRT3


CODE = Path(__file__).resolve().parent
DATA = CODE / "inputs.json"
SMOKE = (
    "analytic-high-density",
    "bridge-first-fast-four",
    "critical-local-refined-1over200",
    "coherent-critical-closed-strip",
    "transport-51over50-taylor-pilot",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(output):
    decoder = json.JSONDecoder()
    remaining = output.lstrip()
    while remaining:
        entry, end = decoder.raw_decode(remaining)
        yield entry
        remaining = remaining[end:].lstrip()


def validate_tree(row):
    tree = row["shape_tree"]
    require(all(isinstance(number, int) and number >= 0 for number in tree.values()), "Malformed shape tree")
    require(sum(tree.values()) == 2 * tree["split"] + 1, "Incomplete shape tree")
    require(tree.get("rayleigh", 0) + tree.get("coherent", 0) > 0, "Missing strict exterior leaves")
    fields = ("shape_margin_floor", "margin_floor", "minimum_margin")
    key = next((field for field in fields if field in row), None)
    require(key is not None and Fraction(row[key]) > 0, "Nonpositive shape margin")


def validate_run(run, entries):
    kind = run["kind"]
    if kind == "analytic":
        require(len(entries) == 1 and entries[0]["a0"] == "29/8", "Analytic threshold differs")
        require((2 * PI / SQRT3).lo > Interval.point(Fraction(29, 8)).hi, "Missing overlap at density 2")
        return 0

    labels = {
        "critical-local": ("VERIFIED_LOCAL_STRIP", "epsilon_lo", "epsilon_hi"),
        "critical-exterior": ("VERIFIED_OUTSIDE_LOCAL_RADIUS", "epsilon_lo", "epsilon_hi"),
        "cells": ("VERIFIED_CELL", "density_lo", "density_hi"),
    }
    status, left, right = labels[kind]
    accepted = [row for row in entries if row["status"] == status]
    require(len(accepted) == run["count"], f"Wrong result count for {run['name']}")
    edge = Fraction(run["lo"])
    for row in entries:
        for key in ("local_margin_floor", "local_margin_display", "relative_ratio_gain_floor"):
            if key in row:
                require(Fraction(row[key]) > 0, f"Nonpositive local bound in {run['name']}")
    for row in accepted:
        start = Fraction(row.get(left, "0"))
        stop = Fraction(row[right])
        require(edge == start and start < stop, f"Missing interval inside {run['name']}")
        if kind != "critical-local":
            validate_tree(row)
        else:
            require(Fraction(row["local_radius"]) == Fraction(9, 50), "Critical local radius differs")
        if kind == "critical-exterior":
            require(Fraction(row["local_radius"]) == Fraction(9, 50), "Critical exterior radius differs")
        edge = stop
    require(edge == Fraction(run["hi"]), f"Run ended early for {run['name']}")
    return len(accepted)


def replay(run):
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    for setting in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[setting] = "1"
    argv = [sys.executable, "-B"]
    if "hessian_start" in run:
        program = (
            "import sys; from fractions import Fraction as F; "
            "import HESSIAN_REAL_CELL_CERTIFICATE as h; "
            "h.DLO=F(sys.argv[1]); h.DHI=h.DLO+h.STEP; h.main()"
        )
        argv.extend(("-c", program, run["hessian_start"]))
    else:
        argv.extend((str(CODE / run["program"]), *run["args"]))
    completed = subprocess.run(argv, cwd=CODE, env=env, capture_output=True, text=True, check=False)
    if completed.returncode:
        raise RuntimeError(f"{run['name']} returned {completed.returncode}\n{completed.stderr}")
    checked = validate_run(run, list(records(completed.stdout)))
    return run["name"], checked


def check_coverage(manifest):
    cells = [run for run in manifest["inputs"] if run["kind"] == "cells"]
    edge = Fraction(201, 200)
    count = 0
    for run in cells:
        require(edge == Fraction(run["lo"]), f"Missing density before {run['name']}")
        previous = edge
        edge = Fraction(run["hi"])
        require(edge > previous, "Empty density band")
        count += run["count"]
    require(edge == 2 and count == manifest["total_real_cells"] == 2210, "Incomplete real-density coverage")
    for kind in ("critical-local", "critical-exterior"):
        runs = [run for run in manifest["inputs"] if run["kind"] == kind]
        require(len(runs) == 1 and Fraction(runs[0]["lo"]) == 0 and Fraction(runs[0]["hi"]) == Fraction(1, 200), f"Incomplete {kind}")
    require(sum(run["kind"] == "analytic" for run in manifest["inputs"]) == 1, "Missing analytic run")


def main():
    if not __debug__:
        raise RuntimeError("Run the certifier with Python assertions enabled.")
    manifest = json.loads(DATA.read_text())
    check_coverage(manifest)
    known = {run["name"]: run for run in manifest["inputs"]}
    parser = argparse.ArgumentParser(description=__doc__)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument("--all", action="store_true", help="Replay all bands")
    scope.add_argument("--run", action="append", choices=known, metavar="NAME", help="Replay the named band. Repeat for more than one.")
    scope.add_argument("--list", action="store_true", help="List available run names")
    parser.add_argument("--jobs", type=int, default=1, help="Number of parallel single-threaded runs")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("The job count must be positive.")
    if args.list:
        print("\n".join(known))
        return
    names = list(known) if args.all else (args.run or SMOKE)
    chosen = [known[name] for name in names]
    chosen.sort(key=lambda row: row.get("count", 0), reverse=True)
    failures = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(replay, run) for run in chosen]
        for future in as_completed(futures):
            try:
                name, count = future.result()
            except (RuntimeError, ValueError) as error:
                failures.append(str(error))
                print(json.dumps({"error": str(error)}), flush=True)
                continue
            print(json.dumps({"run": name, "verified_entries": count}), flush=True)
    if failures:
        raise RuntimeError(f"{len(failures)} runs failed.")
    print(json.dumps({"complete": True, "runs": len(chosen), "full_cover": args.all,
                      "closed_real_cells": sum(run["count"] for run in chosen if run["kind"] == "cells")}), flush=True)


if __name__ == "__main__":
    main()

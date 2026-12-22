# Verifying the two-cycle in simple CRDT

The four Python files and the manuscript form a computer-assisted proof. The computation checks the geometry and the finite bounds. The analytic estimates in the paper imply the result for an infinite exact orbit.

Use Python 3.13 with the packages listed in requirements.txt. One way to reproduce the computation from this directory is

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py
```

The only input is the polygon and triangulation in geom.py. There is no random initialization or external input file. A successful computation prints 19 numbered rows and ends with PASS. An exception or an incomplete run is inconclusive. The columns give the block number starting at zero, the largest certified upper bound on a consecutive product norm, the bound on the full product norm, and an upper bound on the distance between the block centers. The last diagnostic is for two steps from the last block start. The complete tests run before display rounding.

* `geom.py` uses integer coordinates and determinants. The geodesic-distance argument for the six subdivision passes is in the paper.
* `integrals.py` checks the proposed quadrature moments and encloses all edge lengths and their derivatives. The analytic tail bound comes from the paper. The mpmath node generator supplies proposals only.
* `mapping.py` uses the real chart and ordered lengths to enclose a step and its Jacobian at a dyadic point. All signed sums and matrix operations use real balls.
* `verify.py` checks point defects, matrix products and returns. The output file is not an input to any check.

The reference run used CPython 3.13.3 on macOS arm64, python-flint 0.9.0 with FLINT 3.6.0, and mpmath 1.3.0. Arb used 240-bit midpoint precision and one thread. The included sample output is for comparison. Correctness requires the enclosure semantics of the ball arithmetic implementation, the integer and control operations of Python, and the mathematical bounds in the manuscript. No theorem prover is involved.

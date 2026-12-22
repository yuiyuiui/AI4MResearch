# Computations for the polygonal eigenvalue ratio

Build the article from its parent directory with three passes of `pdflatex -halt-on-error main.tex`. The program files are not needed by TeX. They supply the finite arithmetic tests referred to in the text.

## Replay

Use a writable working directory outside this attachment for the compiler outputs. Run from the directory containing this file. The following example uses an already provisioned Python interpreter and Clang.

```sh
export PYTHON="$(command -v python3)"
export CXX="$(command -v clang++)"
export BUILD_DIR="$(mktemp -d)"
bash replay.sh all > "$BUILD_DIR/full.log" 2>&1
```

One can replace `all` by any one group in the table. The files in this directory must remain together, with the recorded names and line endings. The shell driver stops on a command or pipeline failure. The final completed-group line should appear in the log. Tests using upper and lower endpoints also print bounds for direct comparison with the inequalities in the article. Read the actual bounds when checking these inequalities. A zero process status alone cannot check that the inequalities stated in the text follow.

The calculation used CPython 3.13.3, python-flint 0.9.0, SciPy 1.18.1 and NumPy 2.5.4, on arm64 macOS with Apple Clang 17.0.0. These are the versions used for the reported calculations. The interpreter must run with assertions enabled. Unset PYTHONOPTIMIZE, and do not pass -O to Python. The executable named by PYTHON must accept -B. The shell sets thread counts to one. It needs Bash with pipefail, cmp, tee and a C++17 compiler with signed overflow trapping and support for signed 128-bit integers. Keep the supplied flags, including -ftrapv, -fno-fast-math and -ffp-contract=off. Use IEEE 754 binary64 with gradual underflow and round to nearest for the interval arithmetic. The Python and C++ stages of the binary pipe use the same native numeric representations. The replay requires no network access.

## Order and use

The equations in this table are entry points. Many modules are shared and are imported by the scripts listed in replay.sh. Scripts used only as libraries need not be invoked as programs.

| Group | Use |
| --- | --- |
| disk | Bessel brackets, regular ratios, physical comparison, radial and phase estimates |
| turns | Signed-turn comparisons, including the closed boxes in (149) and (154) |
| four | Square neighborhood and exterior partition in the diagonal chart |
| large | Nonlinear density, transported regular modes and coupled trials |
| middle | Spectral moments and angular estimates for 15 through 31 sides |
| cylinder | Estimates on the logarithmic cylinder for 11 through 14 sides, including preliminary rows at nine and ten |
| nine | Joint phase costs, spectral residuals, and angular comparison at nine and ten |
| eight | Phase, regular modes and projection at eight |
| seven | Spectral restriction and angular estimates at seven, including (J) |
| six | Six-sided spectral budget, angular rows and comparison (203) onward |
| vertices | Pentagon affine comparison, including (V1) and its two inputs |
| five | Pentagon spectral bounds, five-node geometry, regular modes and vertex comparison (B1) |
| remainder | Pentagon metric and linear substitution costs, conditions on endpoints and scalar estimates |
| phase | Exact six-node and five-node angular inequalities, including (218) and (221) |
| integrals | Signed integral estimates and closed-box comparison in (236) |

The trial files prescribe finite linear combinations. The calculations enclose their norm and residual or verify polynomial inequalities for the supplied coefficients. Some floating-point operations select trial vectors, cut directions or positive scalar multipliers. These choices are followed by tests with one-sided bounds. For example, affine4_integer.py rebuilds trial data on the supplied partition. Different linear algebra libraries may select a witness that fails the posterior test. Such a failure must be investigated before using that replay.

The phase group regenerates both integer tables and compares the resulting files with the inputs of the exact tests. The additional phase6geo_round.py check verifies the rounding of all 49,152 angular nodes. The five-node table is checked by two generators. Each subdivision must return PASS with no outstanding box.

In the integrals group only, five6_data.py supplies the interval data to five6_int.cpp. The five multiplier choices are in five6_control.dat. The integer rows are compared byte for byte with five6_int3.txt before being read by five6_cover.cpp. The last test used 14,606 visits, with 1,430 geometric exclusions, 705 dipole exclusions and 4,742 signed exclusions. The maximum depth was 16 and the failure count was zero. The largest reported signed upper bound was -0.0001001117. The analytical estimates for the omitted intervals and the reduction to these rows are in the article.

The arithmetic relies on the stated analytic error bounds and the semantics of the implemented operations. Reproduction of the calculations is distinct from independent verification of these hypotheses, the code, or the mathematical argument.


## Small counts

The small-count calculations include intermediate limits at the stated precision. The 15–17 bounds use the .395 exponent in the small-radius integral. The seven group uses seventh_norm.py and imports routines from seventh_regular.py. Both scripts check that the reciprocal of the dipole trial quotient lies within .01 of 14.66. The vertices group checks the Taylor estimates before and after rounding the coefficients used in the text.

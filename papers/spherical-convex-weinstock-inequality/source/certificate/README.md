# Reproducing the scalar inequalities

These files accompany *The Weinstock inequality for convex domains in a hemisphere*. The finite computations are part of the proof in Sections 3 and 7. They use no data files, network access or third-party numerical packages.

From this directory, with a new output directory named `results`, run

```sh
sh verify.sh results
```

Use Python 3 with `math.isqrt`, a POSIX shell and a C++17 compiler with IEEE binary64 operations, including square root, using round-to-nearest, gradual underflow, no excess precision, no contraction and no fast math. The script defaults to `clang++`. It was tested with Python 3.13.3 and Apple Clang 17.0.0 on arm64. It creates the output directory and leaves the executables and all six text logs there. Supply a different output directory on a repeat run.

A successful run exits with status zero. The console should report four certificate checks for the ambient dimensions 3 through 6 and end with `All comparison intervals match, m=6 to 199`. The C++ dimension parameter is the boundary dimension, one less than the ambient dimension. The full run is needed. The summary checker tests the coverage reported by the programs and requires their actual outputs.

## How the files correspond to the proof

* `s3.py` supplies integer intervals with scale 10^24, the angular mesh, the tangent check at small radii and the variance comparison for the three-sphere. The files `s4.py`, `s5.py` and `s6.py` use the same grid and implement the Poisson and variance inequalities in Section 3. Each runs its complete comparison as a script. The six-sphere calculation also uses the four-power integral table from `s5.py`.
* `bounds.h` encloses the rescaled radial data and the energy weight. `areas.h` checks supporting lines, excludes small volumes and bounds the admissible area coefficient in Section 7.2.
* `deform.cpp` and `warp.h` implement the mean curvature flow range test and the radial deformation check. The summary rows give the four indices of Section 7.5, with N = 4096.
* `near.cpp`, `kernels.h` and `green.h` implement the supporting hemisphere and gradient bounds, the slope construction and the two polynomial inequalities for the angular comparison. The largest tested volume parameter index in each row must equal the starting index of the deformation comparison in that dimension.
* `certify.py` reads the two summary logs, checks row completeness and rejects inconsistent endpoints or unsuccessful blocks. The numerical choices made in searching for witnesses may depend on the compiler. The deductions rely only on the interval tests for the accepted witnesses and the coverage of all ranges.

The tests concern real intervals of parameters. To check their relevance to the spectral inequality, use the reductions in the manuscript, including the volume scaling, the nonnegative gain from the volume deficit, and the two different arguments for rigidity.

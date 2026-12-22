#!/bin/bash
# Run any one named group, or run all groups in order.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PYTHON="${PYTHON:-python3}"
CXX="${CXX:-clang++}"
flags=(-std=c++17 -O3 -ftrapv -fno-fast-math -ffp-contract=off -Wall -Wextra)
group="${1:-all}"
build="${BUILD_DIR:-./build}"
case "$group" in
    disk|turns|four|large|middle|cylinder|nine|eight|seven|six|vertices|five|remainder|phase|integrals|all) ;;
    *) echo "Unknown group $group" >&2; exit 2 ;;
esac
mkdir -p "$build"
function run_python_check {
    echo ">> $*"
    "$PYTHON" -B "$@"
}
"$PYTHON" -B -c 'import flint,sys,scipy,numpy;assert __debug__;print(sys.version, flint.__version__,scipy.__version__,numpy.__version__)'
if [[ "$group" = all || "$group" = disk ]]; then
    run_python_check regular_check.py
    run_python_check ab_weights.py 164
    run_python_check ab_moments.py
    run_python_check green_bounds.py 168 4096
    run_python_check short_radial.py 168 2048
    run_python_check short_dual.py 1024
    run_python_check phase_constants.py
    run_python_check angular_low.py 168
fi
if [[ "$group" = all || "$group" = turns ]]; then
    run_python_check sign_certificate.py 164 22,22,2048 23,24,1024 25,28,512 29,36,256 37,48,256 49,64,256 65,95,256 96,127,256
    run_python_check radius_certificate.py
    run_python_check convolution_check.py
    run_python_check six_check.py
    run_python_check pentagon_check.py
    run_python_check green_trial.py 164
    run_python_check quadrilateral_check.py
fi
if [[ "$group" = all || "$group" = four ]]; then
    run_python_check affine4_square.py
    run_python_check affine4_integer.py
fi
if [[ "$group" = all || "$group" = large ]]; then
    run_python_check core_bounds.py 164
    run_python_check filter_bounds.py 164
    run_python_check mixture_bounds.py
    run_python_check projection_check.py
    run_python_check shared_phase.py
    run_python_check shared_mode.py
fi
if [[ "$group" = all || "$group" = middle ]]; then
    run_python_check balance_repair.py
    run_python_check balance_trials.py
    run_python_check balance_phase.py
    run_python_check balance_finish.py
    run_python_check two_counts.py
    run_python_check row_certificate.py
    run_python_check row_spectral.py
    run_python_check first_pair.py
    run_python_check interpolation.py
    run_python_check counts15_rows.py
    run_python_check counts15_spectral.py
    run_python_check counts15_scalar.py
fi
if [[ "$group" = all || "$group" = cylinder ]]; then
    run_python_check sixth_spectral.py
    run_python_check split_rows.py
    run_python_check sixth_regular.py
    run_python_check angular_pair.py
    run_python_check localized.py
    run_python_check cylinder_scalar.py
fi
if [[ "$group" = all || "$group" = nine ]]; then
    run_python_check frob_phase.py 164
    run_python_check ninth_spectral.py
    run_python_check ninth_regular.py
    run_python_check ninth_residual.py
    run_python_check ninth_local.py
    run_python_check ninth_angular.py
    run_python_check tenth_local.py
    run_python_check tenth_angular.py
    run_python_check ninth_core.py
    run_python_check adj9_check.py
fi
if [[ "$group" = all || "$group" = eight ]]; then
    run_python_check frob_eight.py 164
    run_python_check adj9_eight.py
    run_python_check eighth_stronger.py
    run_python_check eighth_regular.py
    run_python_check eighth_residual.py
    run_python_check eighth_radial.py
    run_python_check eighth_paired.py
    run_python_check eighth_mean.py
    run_python_check eighth_improved.py
fi
if [[ "$group" = all || "$group" = seven ]]; then
    run_python_check seventh_spectral.py
    run_python_check seventh_spacing.py
    run_python_check frob_seven.py 164
    run_python_check seventh_norm.py
    run_python_check seventh_radial.py
    run_python_check seventh_mean.py
    run_python_check seventh_dual.py
    run_python_check seventh_bound.py
    run_python_check seventh_schur_bound.py
    run_python_check adj7_base.py
    run_python_check adj7_joint.py
    run_python_check seventh_mass.py
    run_python_check seventh_project.py
    run_python_check seventh_core.py
fi
if [[ "$group" = all || "$group" = six ]]; then
    run_python_check hexspec_budget.py 164
    run_python_check frob_six.py 164
    run_python_check hexagon_norm.py
    run_python_check hexagon_radial.py
    run_python_check hexagon_project.py
    run_python_check hexagon_center.py
    run_python_check hexagon_metric.py
    run_python_check hexagon_dual_full.py
    run_python_check hexagon_mass.py
    run_python_check hexagon_bound.py
    run_python_check hexagon_weights_bound.py
    run_python_check adj6_angular.py
    run_python_check adj6_refined.py
    run_python_check hexagon_comparison.py
fi
if [[ "$group" = all || "$group" = vertices ]]; then
    run_python_check affine5_check.py
    run_python_check affine5_trace.py
    run_python_check affine5ext_certificate.py
fi
if [[ "$group" = all || "$group" = five ]]; then
    run_python_check verify.py 164
    run_python_check pentspec_chart.py 164
    run_python_check verify.py 224
    run_python_check five_green.py
    run_python_check five18_norm2.py
    run_python_check five18_radial.py
    run_python_check five_variance.py
    run_python_check five_bridge_final.py
    run_python_check pentspec6_geometry.py 164
    run_python_check affine5link_kernel.py
    run_python_check affine5link_cover.py
fi
if [[ "$group" = all || "$group" = remainder ]]; then
    run_python_check adj5cert_metric.py
    run_python_check adj5cert_linear.py
    run_python_check five_dual_raw.py
    run_python_check five6_endpoints.py
    run_python_check five6_distortion.py
    run_python_check five6_prereq.py
fi

if [[ "$group" = all || "$group" = phase ]]; then
    echo ">> phase6geo_table.py and phase6geo_exact.cpp"
    "$PYTHON" -B phase6geo_table.py | cmp - phase6geo_data2.dat
    run_python_check phase6geo_round.py
    "$CXX" "${flags[@]}" -o "$build/phase6geo" phase6geo_exact.cpp
    for row in "43 28 3408 1000" "40 27 3408 1000" "40 25 3408 550" "35 24 3408 500"; do
        "$build/phase6geo" $row < phase6geo_data2.dat
    done
    echo ">> five_phase_table.py and five_phase_exact.cpp"
    "$PYTHON" -B five_phase_table.py | cmp - five_phase_data.dat
    "$CXX" "${flags[@]}" -o "$build/five_phase" five_phase_exact.cpp
    for row in "52 33 3900 1000" "44 29 3000 1000" "34 25 2000 1000" "30 23 1250 1000" "27 22 750 1000" "26 21 400 1000" "40 29 3900 500" "34 25 3900 400" "31 23 3900 300"; do
        "$build/five_phase" $row < five_phase_data.dat
    done
    echo ">> five_price_table.py and five_price_exact.cpp"
    "$PYTHON" -B five_price_table.py | cmp - five_phase_data.dat
    "$CXX" "${flags[@]}" -o "$build/five_price" five_price_exact.cpp
    for row in "53 34 3900 1000" "46 30 3000 1000" "37 27 2000 1000" "32 24 1250 1000" "29 23 750 1000" "27 22 400 1000" "43 30 3900 500" "37 27 3900 400" "33 25 3900 300"; do
        "$build/five_price" $row < five_phase_data.dat
    done

fi
if [[ "$group" = all || "$group" = integrals ]]; then
    echo ">> five6_int.cpp, five6_data.py and five6_cover.cpp"
    "$CXX" "${flags[@]}" -o "$build/five6_int" five6_int.cpp
    "$CXX" "${flags[@]}" -o "$build/five6_cover" five6_cover.cpp
    N=2048 W=3072 M3=.338 "$PYTHON" -B five6_data.py | "$build/five6_int" five6_control.dat | tee "$build/rows.txt"
    cmp five6_int3.txt "$build/rows.txt"
    "$build/five6_cover" "$build/rows.txt"
fi
echo "Completed group $group"

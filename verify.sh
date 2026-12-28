#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMPDIR_BUILD="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BUILD"' EXIT

# 1. Strictly compile zero-dep ISO C++17 engine and verify byte-identical deterministic rebuild
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$SCRIPT_DIR/src/box3d_paircorr.cpp" -o "$TMPDIR_BUILD/box3d_paircorr"
"$TMPDIR_BUILD/box3d_paircorr" "$TMPDIR_BUILD/sim_out" >/dev/null

for f in box_ensemble_stats.csv pair_correlation_curves.csv scaling_convergence.csv \
         margulis_alpha3_scan.csv oppenheim_nml_test.csv unit_cube_exact_mult.csv sim_summary.json; do
    diff -u "$SCRIPT_DIR/data/$f" "$TMPDIR_BUILD/sim_out/$f"
done
echo "CPP17_DETERMINISTIC_REBUILD=7/7_BYTE_IDENTICAL"

# 2. Run strict Python verifier (refuses python3 -O)
python3 -B "$SCRIPT_DIR/verify.py" "$@"

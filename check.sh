#!/usr/bin/env bash
# Quick verification of AI-PHYSICS-LAB.
#   ./check.sh               unit tests + checks of the stored experiment outputs against the claims (~5 s)
#   ./check.sh --rerun-fast  first re-run the quick experiments (E01, E02, E03, E08, E09, E10, E11; a few minutes)
# The long runs (E04-E07, up to ~30 min each) are re-run by hand with the commands in each
# experiments/*/command.txt.
set -euo pipefail
cd "$(dirname "$0")"
python3 -m pytest -q tests
if [[ "${1:-}" == "--rerun-fast" ]]; then
  run() { mkdir -p "experiments/$2"; python3 -I "scripts/$1.py" > "experiments/$2/stdout.txt" 2>&1; echo "re-ran $1"; }
  run e01_lagrange_points E01_lagrange_points
  run e02_linear_stability E02_linear_stability
  run e03_hill_regions E03_hill_regions
  run e08_figure_eight E08_figure_eight
  run e09_alcubierre_energy E09_alcubierre_energy
  run e10_problem_checks E10_problem_checks
  run e11_warp_energy_bound E11_warp_energy_bound
fi
python3 -I scripts/verify_results.py

#!/bin/bash
# Check the POLARSO Laplace solver end to end: a short photo-emission run
# (20 steps, 200 nm gap) with the solver switched on by tests/polarso/polarso.
#
# Usage: tests/polarso_check.sh path/to/RUMDEED.out
#
# The binary must be built with POLARSO=yes. The check fails unless the run
# exits with status 0, the solver finishes in every time step, and PARDISO's
# direct solve never falls back to the iterative solver (a fallback means the
# matrix is close to singular, as with the old open-boundary rows).

set -u

if [ $# -ne 1 ]; then
  echo "Usage: $0 path/to/RUMDEED.out"
  exit 2
fi

binary=$(realpath "$1")
case_dir="$(dirname "$(realpath "$0")")/polarso"
work_root=$(mktemp -d)
trap 'rm -rf "$work_root"' EXIT

steps=20
mkdir -p "$work_root/pos" "$work_root/accel"
cp "$case_dir"/input "$case_dir"/polarso "$case_dir"/laser "$case_dir"/work "$work_root/"

(cd "$work_root" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} "$binary" > log 2>&1)
status=$?
log="$work_root/log"

failed=0
if [ "$status" -ne 0 ]; then
  echo "FAILED: exit status $status (expected 0)"
  failed=1
fi
solves=$(grep -c 'Polarso: done' "$log")
if [ "$solves" -ne "$steps" ]; then
  echo "FAILED: solver finished in $solves of $steps steps"
  failed=1
fi
if grep -q 'Polarso: switching to iterative solver' "$log"; then
  echo "FAILED: direct solve fell back to the iterative solver"
  failed=1
fi

if [ "$failed" -ne 0 ]; then
  echo "Last lines of the log:"
  tail -n 30 "$log"
  exit 1
fi
echo "POLARSO check passed ($solves solves, no iterative fallback)"

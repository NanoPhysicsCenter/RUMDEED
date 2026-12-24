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

# run_grid <name> <expected status> <sed script for polarso> [<sed script for input>]
run_grid() {
  local dir="$work_root/$1" result
  mkdir -p "$dir/pos" "$dir/accel"
  cp "$case_dir"/laser "$case_dir"/work "$dir/"
  sed "$3" "$case_dir/polarso" > "$dir/polarso"
  sed "s/STEPS = 20/STEPS = 2/; ${4:-}" "$case_dir/input" > "$dir/input"
  (cd "$dir" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} "$binary" > log 2>&1)
  result=$?
  if [ "$result" -eq "$2" ] && { [ "$2" -eq 0 ] || grep -q 'RUMDEED: ERROR.*\(polarso\|POLARSO\)' "$dir/log"; }; then
    echo "PASSED: $1 (exit $result)"
  else
    echo "FAILED: $1 (exit $result, expected $2)"
    tail -n 5 "$dir/log"
    failed=1
  fi
}

run_grid zero-step       1 's/polarso_step = 5.0d0/polarso_step = 0.0d0/'
run_grid nan-step        1 's/polarso_step = 5.0d0/polarso_step = NaN/'
run_grid zero-size       1 's/polarso_dim = 100.0d0/polarso_dim = 0.0d0/'
run_grid coarse-grid     1 's/polarso_step = 5.0d0/polarso_step = 100.0d0/'
run_grid above-cathode   1 's/-50.0d0, 0.0d0/-50.0d0, 20.0d0/'
run_grid four-points     0 's/polarso_step = 5.0d0/polarso_step = 60.0d0/'
run_grid emitter-dim-z   0 '' 's/EMITTERS_DIM(1:3, 1) = 100.0d0, 100.0d0, 0.0d0/EMITTERS_DIM(1:3, 1) = 100.0d0, 100.0d0, 10.0d0/'

# More threads than cores with OMP_DYNAMIC, where OpenMP changes the number of
# threads during the run. PARDISO crashed when that was allowed.
cores=""
if command -v taskset > /dev/null; then cores="taskset -c 0-1"; fi
export OMP_NUM_THREADS=8 OMP_DYNAMIC=true
binary_save=$binary
binary="$work_root/limited.sh"
printf '#!/bin/bash\nexec %s "%s"\n' "$cores" "$binary_save" > "$binary"
chmod +x "$binary"
run_grid omp-dynamic     0 ''

if [ "$failed" -ne 0 ]; then
  echo "Last lines of the log:"
  tail -n 30 "$log"
  exit 1
fi
echo "POLARSO check passed ($solves solves, no iterative fallback)"

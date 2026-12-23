#!/bin/bash
# Check that RUMDEED rejects bad input with a non-zero exit status, and that
# valid edge cases (disabled planes) run to the end with exit status 0.
#
# Usage: tests/input_checks.sh path/to/RUMDEED.out
#
# Each case runs in its own temporary directory with tests/input modified by a
# sed script. The production cases use EMISSION_MODE = 10 (planar field
# emission) for a few time steps, which also smoke-tests a full run.

set -u

if [ $# -ne 1 ]; then
  echo "Usage: $0 path/to/RUMDEED.out"
  exit 2
fi

binary=$(realpath "$1")
tests_dir=$(dirname "$(realpath "$0")")
work_root=$(mktemp -d)
trap 'rm -rf "$work_root"' EXIT

failed=0

# run_case <name> <expected exit status> <sed script for tests/input, or "-" for no input file>
#          [sed script for tests/work] [directory with data files to link into the run]
run_case() {
  local name=$1 expected=$2 script=$3 work_script=${4:-} data_dir=${5:-}
  local dir="$work_root/$name"
  mkdir -p "$dir/pos" "$dir/accel"
  if [ -n "$work_script" ]; then
    sed -e "$work_script" "$tests_dir/work" > "$dir/work"
  else
    cp "$tests_dir/work" "$dir/work"
  fi
  if [ "$script" != "-" ]; then
    sed -e "$script" "$tests_dir/input" > "$dir/input"
  fi
  if [ -n "$data_dir" ]; then
    ln -s "$data_dir"/*.txt "$dir/"
  fi
  (cd "$dir" && OMP_NUM_THREADS=2 "$binary" > log 2>&1)
  local status=$?
  if [ "$status" -eq "$expected" ]; then
    echo "PASSED: $name (exit $status)"
  else
    echo "FAILED: $name (exit $status, expected $expected)"
    tail -n 5 "$dir/log"
    failed=1
  fi
}

# A short planar field emission run instead of the test suite
short_run='s/EMISSION_MODE = 0/EMISSION_MODE = 10/; s/STEPS = 2000/STEPS = 10/'

run_case no-input-file      1 -
run_case zero-gap           1 "$short_run; s/BOX_DIM = 0.0d0, 0.0d0, 1000.0d0/BOX_DIM = 0.0d0, 0.0d0, 0.0d0/"
run_case zero-time-step     1 "$short_run; s/TIME_STEP = 0.25d-3/TIME_STEP = 0.0d0/"
run_case zero-steps         1 "$short_run; s/STEPS = 10/STEPS = 0/"
run_case negative-emitter   1 "$short_run; s/EMITTERS_DIM(1:3, 1) = 100.0d0/EMITTERS_DIM(1:3, 1) = -100.0d0/"
run_case thermionic-mode-4  1 "s/EMISSION_MODE = 0/EMISSION_MODE = 4/"
run_case unknown-mode       1 "s/EMISSION_MODE = 0/EMISSION_MODE = 77/"
run_case mode10-circle      1 "$short_run; s/EMITTERS_TYPE(1) = 2/EMITTERS_TYPE(1) = 1/"
run_case mode10-no-type     1 "$short_run; /EMITTERS_TYPE(1) = 2/d"
run_case mode10-ring        0 "$short_run; s/EMITTERS_TYPE(1) = 2/EMITTERS_TYPE(1) = 4/; s/100.0d0, 100.0d0, 0.0d0/100.0d0, 100.0d0, 20.0d0/"
run_case unknown-keyword    1 "$short_run; s|^/|  NOT_A_KEYWORD = 1,\n/|"
# tests/work is a 1x1 checkerboard: line 1 the type, line 2 the size, line 3 the value
run_case work-zero-value    1 "$short_run" '3s/.*/0.0/'
run_case work-zero-size     1 "$short_run" '2s/.*/0 1/'
run_case disabled-planes    0 "$short_run; s|^/|  PLANES_N = 3,\n  PLANES_Z(1:3) = -1.0d0, 500.0d0, -1.0d0,\n/|"
# The mesh data supplied for the cylindrical tip must load and run
run_case cylinder-data      0 "s/EMISSION_MODE = 0/EMISSION_MODE = 11/; s/STEPS = 2000/STEPS = 3/; s/BOX_DIM = 0.0d0, 0.0d0, 1000.0d0/BOX_DIM = 0.0d0, 0.0d0, 4.0d5/" \
         "" "$tests_dir/../data/Cylinder-CNT"

if [ "$failed" -ne 0 ]; then
  echo "Some input checks FAILED"
  exit 1
fi
echo "All input checks passed"

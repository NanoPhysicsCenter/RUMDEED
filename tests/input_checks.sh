#!/bin/bash
# Check that RUMDEED rejects bad input with a non-zero exit status, and that
# valid edge cases (disabled planes) run to the end with exit status 0.
#
# Usage: tests/input_checks.sh path/to/RUMDEED.out
#
# Each case runs in its own temporary directory with tests/input modified by a
# sed script. The production cases use EMISSION_MODE = 10 (planar field
# emission) for a few time steps, which also smoke-tests a full run. The last
# cases check that SIGINT and SIGUSR1 stop a run in order.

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
run_case mode10-wide-ring   1 "$short_run; s/EMITTERS_TYPE(1) = 2/EMITTERS_TYPE(1) = 4/; s/100.0d0, 100.0d0, 0.0d0/100.0d0, 100.0d0, 120.0d0/"
# Required variables that are missing
for name in V_S BOX_DIM TIME_STEP STEPS EMISSION_MODE NREMIT; do
  run_case "missing-$name"  1 "$short_run; /^ *$name = /d"
done
# Values that make no sense for the selected mode. add_line puts a line at the end of the namelist
add_line() { echo "$short_run; s|^/|  $1,\\n/|"; }
run_case zero-emitter       1 "$short_run; s/EMITTERS_DIM(1:3, 1) = 100.0d0/EMITTERS_DIM(1:3, 1) = 0.0d0/"
run_case missing-emitter    1 "$short_run; /EMITTERS_DIM/d"
run_case tip-no-height      1 "s/EMISSION_MODE = 0/EMISSION_MODE = 3/; s/EMITTERS_TYPE(1) = 2/EMITTERS_TYPE(1) = 1/"
run_case tip-zero-voltage   1 "s/EMISSION_MODE = 0/EMISSION_MODE = 3/; s/EMITTERS_TYPE(1) = 2/EMITTERS_TYPE(1) = 1/; s/100.0d0, 100.0d0, 0.0d0/900.0d0, 100.0d0, 100.0d0/; s/V_S = 2.0d3/V_S = 0.0d0/"
gas_data="$tests_dir/../Examples/Ion" # Cross sections, without them every collision mode fails
run_case collisions-on      0 "$(add_line 'COLLISION_MODE = 1')" "" "$gas_data"
run_case negative-pressure  1 "$(add_line 'P_ABS = -1.0d0')"
run_case unknown-collisions 1 "$(add_line 'COLLISION_MODE = 7')" "" "$gas_data"
run_case collisions-no-gas  1 "$(add_line 'COLLISION_MODE = 1, P_ABS = 0.0d0')" "" "$gas_data"
run_case ion-ratio          1 "$(add_line 'COLLISION_MODE = 1, ION_ATOM_RATIO = 1.5d0')" "" "$gas_data"
run_case ion-life-time      1 "$(add_line 'COLLISION_MODE = 1, ION_LIFE_TIME = 0')" "" "$gas_data"
run_case negative-n-ic      1 "$(add_line 'N_IC_MAX = -1')"
run_case zero-atom-rate     1 "$(add_line 'SAMPLE_ATOM_FILE = .TRUE., SAMPLE_ATOM_RATE = 0')"
run_case zero-elec-rate     1 "$(add_line 'SAMPLE_ELEC_FILE = .TRUE., SAMPLE_ELEC_RATE = 0')"
run_case cuba-method        1 "$(add_line 'CUBA_METHOD = 4')"
run_case cuba-maxeval       1 "$(add_line 'CUBA_MAXEVAL = 0')"
run_case cuba-mineval       1 "$(add_line 'CUBA_MINEVAL = 1000, CUBA_MAXEVAL = 999')"
run_case cuba-suave-maxeval 1 "$(add_line 'CUBA_METHOD = 1, CUBA_MINEVAL = 0, CUBA_MAXEVAL = 999')"
run_case cuba-no-accuracy   1 "$(add_line 'CUBA_EPSABS = 0.0d0, CUBA_EPSREL = 0.0d0')"
run_case unknown-keyword    1 "$short_run; s|^/|  NOT_A_KEYWORD = 1,\n/|"
# tests/work is a 1x1 checkerboard: line 1 the type, line 2 the size, line 3 the value
run_case work-zero-value    1 "$short_run" '3s/.*/0.0/'
run_case work-zero-size     1 "$short_run" '2s/.*/0 1/'
# An emission integral that is NaN must stop the run with a message, for every integration method
for method in 1 2 3; do
  run_case "cuba-nan-$method" 1 "$(add_line "CUBA_METHOD = $method")" '3s/.*/NaN/'
  if ! grep -q "ERROR the integration of the emission has no valid result" "$work_root/cuba-nan-$method/log"; then
    echo "FAILED: cuba-nan-$method did not stop in the integration"
    failed=1
  fi
done
# One emitting square out of 10x10 and too few evaluations to find it: the error is larger than the integral
flat_row="6 6 6 6 6 6 6 6 6 6"
flat_rows="$flat_row\\n$flat_row"
spot="2s/.*/10 10/; 3s/.*/$flat_rows\\n6 6 6 3 6 6 6 6 6 6\\n$flat_rows\\n$flat_rows\\n$flat_rows\\n$flat_row/"
run_case cuba-large-error   1 "$(add_line 'CUBA_METHOD = 3, CUBA_MINEVAL = 0, CUBA_MAXEVAL = 200'); s/EMISSION_MODE = 10/EMISSION_MODE = 9/; s/V_S = 2.0d3/V_S = 6.0d3/" "$spot"
if ! grep -q "error in the integration of the emission is larger than the result" "$work_root/cuba-large-error/log"; then
  echo "FAILED: cuba-large-error did not stop in the integration"
  failed=1
fi
# The first line of a particle data file is the number of particles that follow, here mostly atoms
run_case particle-data      0 "$(add_line 'COLLISION_MODE = 3, P_ABS = 1.0d-3, WRITE_PARTICLE_DATA_FILE = .TRUE.')" "" "$gas_data"
data_file="$work_root/particle-data/out/particles-10.dt"
if [ ! -f "$data_file" ] || [ "$(($(head -n 1 "$data_file") + 1))" -ne "$(wc -l < "$data_file")" ]; then
  echo "FAILED: particle-data has a wrong number of particles, or no file"
  failed=1
fi
# All ions of the gas reach their lifetime in the last time step and must be counted in that step
run_case last-step-removal  0 "$(add_line 'COLLISION_MODE = 3, P_ABS = 1.0d-3, ION_ATOM_RATIO = 0.5d0, ION_LIFE_TIME = 10')" "" "$gas_data"
if ! awk 'NR == 10 && $2 == 10 && $5 > 0 { found = 1 } END { exit !found }' "$work_root/last-step-removal/out/absorbed_life.dt"; then
  echo "FAILED: last-step-removal does not count the ions in the last time step"
  failed=1
fi
# No voltage is valid for a planar run, it just emits nothing
run_case zero-voltage       0 "$short_run; s/V_S = 2.0d3/V_S = 0.0d0/"
if grep -qi nan "$work_root/zero-voltage/out/field.dt"; then
  echo "FAILED: zero-voltage wrote NaN to field.dt"
  failed=1
fi
run_case disabled-planes    0 "$short_run; s|^/|  PLANES_N = 3,\n  PLANES_Z(1:3) = -1.0d0, 500.0d0, -1.0d0,\n/|"
# The mesh data supplied for the cylindrical tip must load and run
run_case cylinder-data      0 "s/EMISSION_MODE = 0/EMISSION_MODE = 11/; s/STEPS = 2000/STEPS = 3/; s/BOX_DIM = 0.0d0, 0.0d0, 1000.0d0/BOX_DIM = 0.0d0, 0.0d0, 4.0d5/" \
         "" "$tests_dir/../data/Cylinder-CNT"

# run_signal_case <signal name>: a long run must stop in order when it gets the signal
run_signal_case() {
  local signal=$1 name="signal-$1"
  local dir="$work_root/$name"
  mkdir -p "$dir/pos" "$dir/accel"
  cp "$tests_dir/work" "$dir/work"
  sed -e "$short_run; s/STEPS = 10/STEPS = 100000000/" "$tests_dir/input" > "$dir/input"
  (cd "$dir" && OMP_NUM_THREADS=2 exec "$binary" > log 2>&1) &
  local pid=$! tries
  # Every time step flushes its output, so a filled file means that the main loop is running
  for ((tries = 0; tries < 300; tries++)); do
    if [ -s "$dir/out/field.dt" ] || ! kill -0 "$pid" 2> /dev/null; then break; fi
    sleep 0.1
  done
  kill -s "$signal" "$pid"
  for ((tries = 0; tries < 300; tries++)); do
    if ! kill -0 "$pid" 2> /dev/null; then break; fi
    sleep 0.1
  done
  kill -s KILL "$pid" 2> /dev/null # Only still running if the signal was ignored
  wait "$pid" 2> /dev/null
  local status=$?
  if [ "$status" -eq 0 ] && grep -q "Got signal SIG$signal" "$dir/log" && grep -q "Program finished" "$dir/log"; then
    echo "PASSED: $name (exit $status)"
  else
    echo "FAILED: $name (exit $status, expected 0 and an orderly stop)"
    tail -n 5 "$dir/log"
    failed=1
  fi
}
run_signal_case INT
run_signal_case USR1

if [ "$failed" -ne 0 ]; then
  echo "Some input checks FAILED"
  exit 1
fi
echo "All input checks passed"

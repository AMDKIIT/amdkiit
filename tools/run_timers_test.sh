#!/bin/sh
# Build and run the tests of the timer modules against an existing build.
#   tools/run_timers_test.sh [build-dir]      (default: build)
set -e
B=${1:-build}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OBJ="$ROOT/$B/src/CMakeFiles/amdkiit.dir"
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
cd "$W"
# the unit test needs only kinds, timers and parallel_env (tm_lap prints on the I/O rank)
mpifort -O1 -I "$ROOT/$B/mod" "$ROOT/tools/timers_test.f90" \
  "$OBJ/core/timers.f90.o" "$OBJ/core/kinds.f90.o" "$OBJ/core/parallel_env.f90.o" -o timers_test
./timers_test
# report test: two ranks with different call trees
mpifort -O1 -I "$ROOT/$B/mod" "$ROOT/tools/timers_report_test.f90" \
  "$OBJ/core/timers_report.f90.o" "$OBJ/mpi/mympi.f90.o" \
  "$OBJ/core/timers.f90.o" "$OBJ/core/kinds.f90.o" "$OBJ/core/parallel_env.f90.o" -o timers_report_test
mpirun -np 2 ./timers_report_test > report.log || { cat report.log; exit 1; }
python3 "$ROOT/tools/timing_check.py" report.log --csv timers_report_test.csv \
  --expect apply_H eval_pot || { cat report.log; exit 1; }

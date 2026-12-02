#!/usr/bin/env bash
# Runs one test shard of the GitHub CI (.github/workflows/ci.yml): the suite split into five parts that
# run side by side on GitHub's runners. Together the shards select every ctest test exactly once: the
# propagation gates and the plot runs are split off, and the quick shard takes everything else.
#
# Usage: tools/ci/run_test_shard.sh <shard> <build-dir>
#   shard: quick | propagation-a | propagation-b | propagation-c | plot-runs
# Output: ctest's output, and one JUnit file per ctest call, <build-dir>/junit-<shard>[-<part>].xml,
#   which tools/ci/check_ci_results.py reads.
# Environment: OMP_NUM_THREADS (threads of the C++ tests; the CI sets 4, the runners' CPU count).
# Exit: 0 every test passed, 1 a test failed or none was selected, 2 usage.
# Run time on the runners: docs/CONTRIBUTING.md, section "Continuous integration".
set -euo pipefail

usage() {
  echo "usage: $0 quick|propagation-a|propagation-b|propagation-c|plot-runs <build-dir>" >&2
  exit 2
}
[[ $# -eq 2 ]] || usage
shard=$1
case $shard in
  quick | propagation-a | propagation-b | propagation-c | plot-runs) ;;
  *) usage ;;
esac
if [[ ! -f $2/CTestTestfile.cmake ]]; then
  echo "$0: $2 is not a build directory with tests" >&2
  exit 2
fi
# Absolute: ctest resolves a relative --output-junit path inside the build directory.
build=$(realpath -- "$2")

# The selections (ctest regular expressions). Shards a and b take two of the long propagation gates
# each; shard c the rest of RegressionPropagation, so that a gate added later lands there.
propagation_a='^RegressionPropagation\.Gate3DaiLight(ShortLowZ|ShortSymmetric)$'
propagation_b='^RegressionPropagation\.Gate3DaiLight(MorphShort|Short)$'
propagation_all='^RegressionPropagation\.'
plot_runs='^PlotRuns\.'
not_quick='^(RegressionPropagation|PlotRuns)\.'

# The Python tests (label python: one thread each, plus the plot fixtures' writer) run four side by
# side; the C++ tests one at a time, each with OMP_NUM_THREADS threads (docs/CONTRIBUTING.md "Testing").
python_jobs=4

# Runs ctest on the build with the given selection; the JUnit file is named after the first argument.
run_ctest() {
  local name=$1
  shift
  ctest --test-dir "$build" --no-tests=error --output-on-failure --output-junit "$build/junit-$name.xml" "$@"
}

# Every ctest call runs even when an earlier one failed: a test that never ran would be reported as
# missing by check_ci_results.py and hide the real failure.
status=0
case $shard in
  quick)
    run_ctest quick-python -L python -E "$not_quick" -j "$python_jobs" || status=1
    run_ctest quick-cpp -LE python -E "$not_quick" || status=1
    ;;
  propagation-a) run_ctest propagation-a -R "$propagation_a" || status=1 ;;
  propagation-b) run_ctest propagation-b -R "$propagation_b" || status=1 ;;
  propagation-c) run_ctest propagation-c -R "$propagation_all" -E "$propagation_a|$propagation_b" || status=1 ;;
  plot-runs) run_ctest plot-runs -R "$plot_runs" -j "$python_jobs" || status=1 ;;
esac
exit "$status"

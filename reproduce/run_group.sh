#!/usr/bin/env bash
# Run one group of the screening in twenty variables or of the study in one
# hundred variables, on a machine of its own, with the versions of the paper.
#
#   reproduce/run_group.sh screen 1    # benchmarks.run_screening, group 1
#   reproduce/run_group.sh hundred 2   # benchmarks.run_dimension_100, group 2
#   reproduce/run_group.sh hundred 2 --retry  # its aborted runs, larger caps
#
# The runs are appended to their files in benchmarks/shards, so that the script,
# started again, makes only the missing runs.
set -euo pipefail
kind=$1
group=$2
retry=${3:-}
cd "$(dirname "$0")/.."
if [ ! -x .venv-runs/bin/python ]; then
  python3 -m venv .venv-runs
  .venv-runs/bin/pip install -q --no-deps -r reproduce/requirements-runs.txt
  .venv-runs/bin/pip install -q --no-deps -e .
fi
export PYTHONPATH=src:. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAYON_NUM_THREADS=1 BENCHMARK_COMPACT_HISTORY=1
.venv-runs/bin/python reproduce/check_machine.py
case $kind in
  screen) .venv-runs/bin/python -m benchmarks.run_screening run --group "$group" $retry ;;
  hundred) .venv-runs/bin/python -m benchmarks.run_dimension_100 run --group "$group" $retry ;;
  *) echo "unknown kind $kind" >&2; exit 2 ;;
esac
echo "group $kind $group done"

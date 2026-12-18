#!/usr/bin/env bash
# Run some steps of reproduce/analytic.sh on a machine of its own, with the
# versions of the paper, then stage their runs and outputs for a commit.
#
#   reproduce/run_part.sh baselines variants   # any steps of analytic.sh
#
# The runs are kept as soon as each ends, in benchmarks/.statistics/ (not
# versioned, hence staged with -f) or benchmarks/shards/, so that the script,
# started again after an interruption, makes only the missing runs.
set -euo pipefail
cd "$(dirname "$0")/.."
if [ ! -x .venv-runs/bin/python ]; then
  python3 -m venv .venv-runs
  .venv-runs/bin/pip install -q --no-deps -r reproduce/requirements-runs.txt
  .venv-runs/bin/pip install -q --no-deps -e .
fi
export PATH=$PWD/.venv-runs/bin:$PATH PYTHONPATH=src:.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
python reproduce/check_machine.py
reproduce/analytic.sh "$@"
for path in benchmarks/.statistics benchmarks/.data_profiles benchmarks/shards docs/_static; do
  [ -e "$path" ] && git add -f "$path"
done
echo "steps $* done"

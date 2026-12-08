#!/usr/bin/env bash
# Run one shard of the scaled dimension study and push its runs.
#
#   bash benchmarks/shard_session.sh <shard>   # shard from 1 to 20
#
# The script installs the environment in .venv-shard, runs the shard with
# benchmarks.run_shard and, every 30 minutes and at the end, commits the files
# of benchmarks/shards/ and pushes them to the branch of the study. Run again,
# it skips the finished runs.
set -u
BRANCH=ccr-36c812bc-ccp4na
cd "$(dirname "$0")/.."
ROOT=$PWD
export PYTHONPATH=$ROOT:$ROOT/src OMP_NUM_THREADS=1

case "${1:-}" in
  1) SHARDS=("20 density_10_probes_8 ackley --seeds 808"
             "20 density_10_probes_8 styblinski_tang --seeds 1111 1212 1313 1414 1515 1616 1717 1818 1919") ;;
  2) SHARDS=("20 density_10_probes_8 griewank") ;;
  3) SHARDS=("20 density_10_probes_16 rastrigin") ;;
  4) SHARDS=("20 density_10_probes_16 ackley") ;;
  5) SHARDS=("20 density_10_probes_16 styblinski_tang") ;;
  6) SHARDS=("20 density_10_probes_16 griewank") ;;
  7) SHARDS=("20 swept rastrigin ackley styblinski_tang griewank") ;;
  8) SHARDS=("20 density_10_euclidean_diameter rastrigin") ;;
  9) SHARDS=("20 density_10_euclidean_diameter ackley") ;;
  10) SHARDS=("20 density_10_euclidean_diameter styblinski_tang") ;;
  11) SHARDS=("20 density_10_euclidean_diameter griewank") ;;
  12) SHARDS=("@benchmarks.run_challenge --all --methods density_10") ;;
  13) SHARDS=("@benchmarks.run_dimension_100 run --group 1") ;;
  14) SHARDS=("@benchmarks.run_dimension_100 run --group 2") ;;
  15) SHARDS=("@benchmarks.run_dimension_100 run --group 3") ;;
  16) SHARDS=("@benchmarks.run_dimension_100 run --group 4") ;;
  17) SHARDS=("@benchmarks.run_dimension_100 run --group 5") ;;
  18) SHARDS=("@benchmarks.run_dimension_100 run --group 6") ;;
  19) SHARDS=("@benchmarks.run_dimension_100 run --group 7") ;;
  20) SHARDS=("@benchmarks.run_dimension_100 run --group 8") ;;
  *) echo "usage: bash benchmarks/shard_session.sh <1-20>"; exit 2 ;;
esac

if [ ! -x .venv-shard/bin/python ]; then
  python3 -m venv .venv-shard
  .venv-shard/bin/pip install -q -e . "gemseo[all]==6.3.3" \
    "gemseo-bilevel-outer-approximation==0.1.1" "ortools==9.15.6755" \
    "scipy==1.15.2" "numpy==2.3.3" "cma==4.6.0" "gemseo-benchmark==4.0.1" || exit 1
fi
PY=$ROOT/.venv-shard/bin/python

push() {
  [ -d benchmarks/shards ] || return 0
  git add -f benchmarks/shards
  git diff --cached --quiet && return 0
  git commit -q -m "bench(dimensions): runs of shard $1"
  for attempt in 1 2 3 4 5; do
    git pull -q --rebase origin "$BRANCH" && git push -q origin "HEAD:$BRANCH" && return 0
    sleep $((attempt * 15))
  done
  echo "push failed"
}

(while sleep 1800; do push "$1"; done) &
PUSHER=$!
for shard in "${SHARDS[@]}"; do
  # shellcheck disable=SC2086
  if [ "${shard#@}" != "$shard" ]; then
    $PY -m ${shard#@}
  else
    $PY -m benchmarks.run_shard $shard
  fi
done
kill "$PUSHER"
push "$1"
wc -l benchmarks/shards/*.jsonl; tail -n 3 benchmarks/shards/challenge-100/*.log 2>/dev/null
cat benchmarks/shards/*-aborts.json
echo "shard $1 done"

#!/usr/bin/env bash
# Run one group of the screening in twenty variables and push its runs.
#
#   bash benchmarks/screen_session.sh <group>   # group from 1 to 8
#
# The script installs the environment in .venv-shard, runs the group with
# benchmarks.run_screening and, every 30 minutes and at the end, commits the
# files of benchmarks/shards/ and pushes them to the branch of the study. Run
# again, it skips the finished runs.
set -u
BRANCH=ccr-36c812bc-ccp4na
cd "$(dirname "$0")/.."
ROOT=$PWD
export PYTHONPATH=$ROOT:$ROOT/src OMP_NUM_THREADS=1

case "${1:-}" in
  [1-8]) ;;
  *) echo "usage: bash benchmarks/screen_session.sh <1-8>"; exit 2 ;;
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
  git commit -q -m "bench(dimensions): screening runs of group $1"
  for attempt in 1 2 3 4 5; do
    git pull -q --rebase origin "$BRANCH" && git push -q origin "HEAD:$BRANCH" && return 0
    sleep $((attempt * 15))
  done
  echo "push failed"
}

(while sleep 1800; do push "$1"; done) &
PUSHER=$!
$PY -m benchmarks.run_screening run --group "$1"
kill "$PUSHER"
push "$1"
wc -l benchmarks/shards/screen-*.jsonl
cat benchmarks/shards/screen-*-aborts.json
echo "group $1 done"

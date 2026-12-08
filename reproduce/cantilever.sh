#!/usr/bin/env bash
# Run the short cantilever of the paper, in the GGP environment
# (reproduce/install-ggp.sh).
#
# Usage: reproduce/cantilever.sh <GGP clone> [<method> ...]
#        methods: mma multistart box_low box_high cmaes ipop_cmaes tunneling
#                 figures (default: all of them, the figures last)
#
# Every method is one sequential run of 56000 designs at most, one process each
# (the tunneling, four); they can be submitted as separate jobs. Each analysis is
# cached in benchmarks/shards/ggp-cantilever-mna/<method>.cache.bin, so that a
# run interrupted and submitted again replays its analyses and resumes. The log
# of a method is written afresh by every run: a resumed run logs its replayed
# analyses again, and parallel_time.py reads the log of one whole run.
set -euo pipefail
cd "$(dirname "$0")/.."
HERE=$(pwd)
GGP_DIR=$(cd "${1:?the directory of the GGP clone}" && pwd)
shift
OUT=$HERE/benchmarks/shards/ggp-cantilever-mna
LOGS=$OUT/logs
mkdir -p "$LOGS"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
STUDY=$HERE/benchmarks/cantilever/ggp_study.py

run() {
  case "$1" in
    mma|multistart|box_low|box_high|cmaes|ipop_cmaes)
      (cd "$GGP_DIR" && python "$STUDY" "$1" --preset short_cantilever_mna \
        --cache "$OUT/$1.cache.bin" --out "$OUT" 2>&1 | tee "$LOGS/$1.log") ;;
    tunneling)
      (cd "$GGP_DIR" && python "$HERE/benchmarks/cantilever/classic_tunneling.py" \
        --preset short_cantilever_mna --budget 56000 --processes 4 \
        --out "$OUT/tunneling" 2>&1 | tee "$LOGS/tunneling.log") ;;
    figures)     # tab:cantilever, Fig. cantilever, cantilever-parallel, cantilever-time
      (cd "$GGP_DIR" && python "$STUDY" summary --out "$OUT")
      (cd "$GGP_DIR" && python "$HERE/benchmarks/cantilever/cantilever_figure.py" \
        densities --out "$OUT/densities.json")
      mkdir -p paper/figures
      python benchmarks/cantilever/cantilever_figure.py plot \
        --densities "$OUT/densities.json" --out paper/figures/cantilever_ggp.png
      if [ -f "$OUT/box_low.cache.bin" ]; then
        python benchmarks/cantilever/parallel_time.py extract --logs "$LOGS"
      fi
      python benchmarks/cantilever/parallel_time.py plot ;;
    *)
      echo "unknown method $1" >&2; exit 2 ;;
  esac
}

[ $# -gt 0 ] || set -- mma multistart box_low box_high cmaes ipop_cmaes tunneling figures
for m in "$@"; do echo "== $m"; run "$m"; done

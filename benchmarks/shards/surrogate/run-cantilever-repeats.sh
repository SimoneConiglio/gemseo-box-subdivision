#!/usr/bin/env bash
# Repetitions on the short cantilever: both masters from the boxes of one seed.
#
# Usage, from the root of the repository:
#   benchmarks/shards/surrogate/run-cantilever-repeats.sh <directory> <step> [<seed>]
# Steps: install (conda environment and GGP code in the directory), check (two
# short runs, about five minutes), run (the two runs of a seed, four hours or
# more; launched again, it resumes from the caches of the directory), check4 and
# run4 (the same for the surrogate with four probes; for run4, one or more seeds,
# run at the same time, "rule" being the deterministic covers of the method).
set -euo pipefail
HERE=$(pwd)
DIR=$(mkdir -p "$1" && cd "$1" && pwd)
STEP=$2
export MAMBA_ROOT_PREFIX=$DIR/mamba PATH=$DIR/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

study() { # <master> <design seed> <other arguments>
  local master=$1 seed=$2
  shift 2
  local design=(--design-seed "$seed" --seed "$seed")
  [ "$seed" != rule ] || design=()
  (cd "$DIR/ggp" && PYTHONPATH=$HERE:$HERE/src micromamba run -n ggp-paper python \
    "$HERE/benchmarks/cantilever/surrogate_study.py" "$master" \
    "${design[@]}" "$@")
}

case $STEP in
  install)
    mkdir -p "$DIR/bin" "$DIR/package"
    if [ ! -x "$DIR/bin/micromamba" ]; then
      curl -fsSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.0.5-0.tar.bz2 |
        tar -xj -C "$DIR/package" bin/micromamba
      mv "$DIR/package/bin/micromamba" "$DIR/bin/"
    fi
    # The packages of the runs of ``cantilever/``, without solving again.
    lists=$HERE/benchmarks/shards/surrogate
    [ -d "$DIR/mamba/envs/ggp-paper" ] ||
      micromamba create -y -q -n ggp-paper -f "$lists/cantilever-conda.txt"
    commit=c03c4c9814caa0f0e0f6cc86912baa9d3e1a4907
    [ -d "$DIR/ggp" ] || git clone -q \
      https://github.com/SimoneConiglio/generalized_geometry_projection.git "$DIR/ggp"
    git -C "$DIR/ggp" fetch -q origin $commit
    git -C "$DIR/ggp" checkout -q $commit
    pip="micromamba run -n ggp-paper pip install -q --no-deps"
    $pip -r "$lists/cantilever-pip.txt"
    $pip -e "$DIR/ggp" -e "$HERE"
    echo "INSTALLED"
    ;;
  check)
    for master in surrogate random; do
      study $master 1 --cap 5 --reserve 10 --budget 150 --out "$DIR/check" \
        > "$DIR/check-$master.log" 2>&1 &
    done
    wait
    grep "C =" "$DIR"/check-*.log
    ;;
  run)
    seed=$3
    OUT=$HERE/benchmarks/shards/surrogate/cantilever
    for master in surrogate random; do
      study $master "$seed" --cap 450 --cache "$DIR/$master-$seed.bin" \
        --out "$OUT" >> "$DIR/$master-$seed.log" 2>&1 &
    done
    wait
    ls -l "$OUT"/*"_design_$seed.json"
    echo "ALL DONE"
    ;;
  check4)
    export PYTHONHASHSEED=0
    for seed in 1 rule; do
      study surrogate $seed --probes 4 --cap 5 --reserve 10 --budget 150 \
        --out "$DIR/check" > "$DIR/check4-$seed.log" 2>&1 &
    done
    wait
    grep "C =" "$DIR"/check4-*.log
    ;;
  run4)
    export PYTHONHASHSEED=0
    OUT=$HERE/benchmarks/shards/surrogate/cantilever
    for seed in "${@:3}"; do
      study surrogate "$seed" --probes 4 --cap 450 --cache "$DIR/probes4-$seed.bin" \
        --out "$OUT" >> "$DIR/probes4-$seed.log" 2>&1 &
    done
    wait
    grep "C =" "$DIR"/probes4-*.log
    ls -l "$OUT"/*_probes_4.json
    echo "ALL DONE"
    ;;
  check-start | run-start)
    # The comparison from random initial designs: see benchmarks/structure.
    export PYTHONHASHSEED=0
    OUT=$HERE/benchmarks/structure/cantilever
    budget=(--cap 450)
    many=(--cap 1800)
    if [ "$STEP" = check-start ]; then
      OUT=$DIR/check
      budget=(--cap 5 --reserve 10 --budget 150)
      many=(--cap 50 --budget 150)
    fi
    for run in "${@:3}"; do # <method>-<seed>
      master=${run%-*} seed=${run#*-}
      settings=("${budget[@]}")
      [ "$master" != multistart ] || settings=("${many[@]}")
      cache=()
      [ "$STEP" = check-start ] || cache=(--cache "$DIR/start-$run.bin")
      [ -f "$OUT/${master}_${settings[1]}_start_$seed.json" ] ||
        study "$master" rule --probes 4 --start-seed "$seed" "${settings[@]}" \
          "${cache[@]}" --out "$OUT" >> "$DIR/$STEP-$run.log" 2>&1 &
    done
    wait
    grep "C =" "$DIR/$STEP"-*.log
    echo "ALL DONE"
    ;;
  check-release | run-release)
    # The algorithm with released bounds: see benchmarks/release/PROTOCOL.md.
    export PYTHONHASHSEED=0
    OUT=$HERE/benchmarks/release/cantilever
    settings=(--cap 450)
    if [ "$STEP" = check-release ]; then
      OUT=$DIR/check
      settings=(--cap 5 --release-cap 10 --reserve 10 --budget 150)
    fi
    for run in "${@:3}"; do # <gp|tr>-<seed>
      master=${run%-*} seed=${run#*-}
      cache=()
      [ "$STEP" = check-release ] || cache=(--cache "$DIR/release-$run.bin")
      [ -f "$OUT/release_${master}_${settings[1]}_start_$seed.json" ] ||
        (cd "$DIR/ggp" && PYTHONPATH=$HERE:$HERE/src micromamba run -n ggp-paper python \
          "$HERE/benchmarks/cantilever/release_study.py" "$master" --start-seed "$seed" \
          "${settings[@]}" "${cache[@]}" --out "$OUT") >> "$DIR/$STEP-$run.log" 2>&1 &
    done
    wait
    grep "C =" "$DIR/$STEP"-*.log
    echo "ALL DONE"
    ;;
esac

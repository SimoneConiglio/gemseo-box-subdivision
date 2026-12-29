#!/bin/sh
# Usage, from the root of the repository: benchmarks/structure/run-beam.sh <python> [oa|two]
# The comparison of the methods on the harmonic beams.
D=benchmarks/structure/beam
S=$(seq -s, 8001 8020)
[ "$2" = oa ] && OA=1
[ "$2" = two ] && TWO=1
export PYTHONPATH=src:. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONHASHSEED=0
run() { # <python> <segments> <problems>
  if [ "$TWO" ]; then
    INTERVALS=2 SUB_ITER=50 $1 -W ignore -m benchmarks.master_solvers all \
      $D/two-$2.jsonl gpfull,oafull,randomtrfull,oalsqfull $2 $3 $S
    return
  fi
  if [ "$OA" ]; then
    $1 -W ignore -m benchmarks.master_solvers all $D/oa-$2.jsonl \
      oafull,oalsqfull $2 $3 $S
    $1 -W ignore -m benchmarks.structure.compare_beam oa $2 $3 $S
    return
  fi
  $1 -W ignore -m benchmarks.structure.compare_beam baselines $2 $3 $S
  $1 -W ignore -m benchmarks.surrogate_master all $D/masters-$2.jsonl \
    random_box_0_2_10_10,gp_cut_3_2_10_10 $2 $3 $S
}
run $1 10 beam_clamped_1.5,beam_clamped_6,beam_simple_3,beam_simple_6
run $1 20 beam_clamped_6,beam_simple_1.5,beam_simple_3,beam_simple_6
echo BEAM DONE

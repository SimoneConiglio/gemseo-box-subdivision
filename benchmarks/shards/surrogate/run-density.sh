#!/bin/sh
# Usage: run-density.sh <python> <part> <seeds>
# The comparison with the methods of the paper with 7 and 13 intervals.
D=benchmarks/shards/surrogate
F=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated,rastrigin_shifted,ackley_shifted,griewank_shifted,styblinski_tang_shifted
export PYTHONPATH=src:.
for d in 20 10; do
  for m in 7 13; do
    INTERVALS=$m $1 -m benchmarks.surrogate_master all $D/density-$m-$d-$2.jsonl gp_cut_3_2_10_10 $d $F $3
  done
done
echo PART FINISHED

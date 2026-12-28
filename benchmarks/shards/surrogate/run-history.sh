#!/bin/sh
# Usage: run-history.sh <python> <part> <seeds>
# The runs with 7, 10 and 13 intervals again, with their history.
D=benchmarks/shards/surrogate
F=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated,rastrigin_shifted,ackley_shifted,griewank_shifted,styblinski_tang_shifted
export PYTHONPATH=src:.
for d in 20 10; do
  for m in 10 7 13; do
    INTERVALS=$m $1 -m benchmarks.surrogate_master all $D/history-$m-$d-$2.jsonl gp_cut_3_2_10_10 $d $F $3
  done
done
echo PART FINISHED

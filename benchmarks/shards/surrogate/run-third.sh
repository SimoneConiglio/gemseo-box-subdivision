#!/bin/sh
# Usage: run-third.sh <python> <part> <seeds of the confirmation> <seeds of the paper>
D=benchmarks/shards/surrogate
ALL=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated
export PYTHONPATH=src:.
for d in 20 10; do
  $1 -m benchmarks.surrogate_master all $D/p3-$d-$2.jsonl gp_cut_3_2_10_10 $d $ALL $4
  $1 -m benchmarks.surrogate_master all $D/c3-$d-$2.jsonl gp_cut_3_2,gp_cut_3_2_10_10 $d $ALL,rastrigin_shifted,ackley_shifted $3
done

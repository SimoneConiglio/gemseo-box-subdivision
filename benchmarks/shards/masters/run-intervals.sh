#!/bin/bash
# Usage: run-intervals.sh <directory of setup.sh> <part> <seeds>
# The comparison with 7 and 13 intervals per variable.
export PYTHONPATH=src:. PATH=$1/env/bin:$PATH
F=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated,rastrigin_shifted,ackley_shifted
for d in 10 20; do
  for m in 7 13; do
    INTERVALS=$m python -m benchmarks.master_solvers all benchmarks/shards/masters/intervals-$m-$d-$2.jsonl gpfull,rbfopt,randomtr,oafull $d $F $3
  done
done
echo PART FINISHED

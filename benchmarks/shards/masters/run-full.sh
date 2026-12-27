#!/bin/bash
# Usage: run-full.sh <directory of setup.sh> <part> <seeds>
export CASMOPOLITAN=$1/Casmopolitan PYTHONPATH=src:. PATH=$1/env/bin:$PATH
F=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated,rastrigin_shifted,ackley_shifted
for d in 10 20; do
  python -m benchmarks.master_solvers all benchmarks/shards/masters/full-$d-$2.jsonl uniform,randomtr,rbfopt,nomad,gpfull,oafull $d $F $3
done
echo PART FINISHED

#!/bin/bash
# Usage: run-smt-full.sh <directory of setup.sh> <part> <seeds> [dimensions]
export CASMOPOLITAN=$1/Casmopolitan SMT=$1/smt PYTHONPATH=src:. PATH=$1/env/bin:$PATH
F=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated,rastrigin_shifted,ackley_shifted
for d in ${4:-10 20}; do
  python -m benchmarks.master_solvers all benchmarks/shards/masters/smt-full-$d-$2.jsonl smtint,smtehh $d $F $3
done
echo PART FINISHED

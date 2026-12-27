#!/bin/bash
# Usage: run-trial.sh <directory of setup.sh> <output name> <solvers> <seeds>
export CASMOPOLITAN=$1/Casmopolitan SMT=$1/smt PYTHONPATH=src:. PATH=$1/env/bin:$PATH
python -m benchmarks.master_solvers all benchmarks/shards/masters/trial-$2.jsonl $3 10 rastrigin_shifted,ackley_shifted,griewank_shifted,styblinski_tang_rotated $4

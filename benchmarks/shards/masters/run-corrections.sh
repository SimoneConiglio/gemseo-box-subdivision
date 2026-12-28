#!/bin/bash
# Usage: run-corrections.sh <directory of setup.sh> <part> <seeds> <dimension>
export PYTHONPATH=src:. PATH=$1/env/bin:$PATH
F=rastrigin,ackley,styblinski_tang,griewank,schwefel,levy,lunacek,michalewicz,rastrigin_rotated,styblinski_tang_rotated,rastrigin_shifted,ackley_shifted
python -m benchmarks.master_solvers all benchmarks/shards/masters/corrections-$4-$2.jsonl oalsqfull,oaselfull $4 $F $3
echo PART FINISHED

#!/bin/bash
# Usage: run_pilots_part.sh <directory of setup.sh> <check|smt|casmopolitan> [seed]
# One call runs one batch, which ends within two hours; call it again until it prints PART FINISHED.
export CASMOPOLITAN=$1/Casmopolitan SMT=$1/smt PYTHONPATH=src:. PATH=$1/env/bin:$PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONHASHSEED=0
R=benchmarks/integrated/run_test2.py
if [ "$2" = check ]; then
  python -W ignore $R one pilot-near raw shubert 10 9401 | grep -o '"best": [^,]*'
  exit
fi
export NMAX=10 PART=AB SEEDS=$3 J=4
mkdir -p benchmarks/integrated/pilots
if [ "$2" = smt ]; then
  export MOST=8 LIMIT=3500 TRIES=1; V="pilot-smtehh:raw pilot-smtgower:raw pilot-smtint:raw"
else
  export MOST=4 LIMIT=6900 TRIES=1; V=pilot-casmopolitan:raw
fi
python -W ignore $R benchmarks/integrated/pilots/$2-$3.jsonl $V | tee /tmp/batch-$2-$3.log
grep -q "DONE 0 " /tmp/batch-$2-$3.log && echo PART FINISHED

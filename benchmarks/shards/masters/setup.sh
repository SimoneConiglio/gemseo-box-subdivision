#!/bin/bash
# Usage: setup.sh <directory> <repository>: the environment of the solvers of the master.
set -e
D=$(mkdir -p "$1" && cd "$1" && pwd); R=$(cd "$2" && pwd)
export MAMBA_ROOT_PREFIX=$D/root
cd $D
[ -x micromamba ] || { curl -sSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.0.5-0.tar.bz2 | tar xj bin/micromamba && mv bin/micromamba .; }
[ -x env/bin/bonmin ] || ./micromamba create -y -q -p $D/env -c conda-forge python=3.12 pip "pytorch=*=cpu*" gpytorch coin-or-bonmin ipopt swig cxx-compiler git
export PATH=$D/env/bin:$PATH
[ -d Casmopolitan ] || git clone -q https://github.com/xingchenwan/Casmopolitan
git -C Casmopolitan checkout -q 0c9dd7964b88b3829c20d9d6b7777fd0083d6228
# Names removed from Python and imports the optimizer does not use.
sed -i 's/^from collections import Callable/from collections.abc import Callable/; s/^from test_funcs import \*//' Casmopolitan/bo/localbo_utils.py
env/bin/pip install -q -r $R/benchmarks/shards/masters/requirements.txt
env/bin/pip install -q --no-deps $R
# SMT apart, for it asks for another SciPy; Numba is its own optional accelerator.
[ -d smt ] || env/bin/pip install -q --no-deps --target smt smt==2.15.1 jenn==2.1.1 pydoe==1.8.0 numba==0.68.1 llvmlite==0.50.0
env/bin/python -c "import gemseo_box_subdivision, PyNomad, rbfopt, smac, cmaes, gpytorch; print('ready')"

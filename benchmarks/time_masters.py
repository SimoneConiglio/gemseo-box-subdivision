# Copyright 2026 Simone Coniglio
#
# This program is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License version 3 as published by the Free Software Foundation.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program; if not, write to the Free Software Foundation,
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.

"""Time the surrogate master and the outer approximation along one run.

One line of JSON per call to the master: the boxes solved, the evaluations spent, the
best value, and the seconds spent since the start in the whole run, in the master and
in the fit of the surrogate. A run stopped by a time limit is thus still usable.

Usage: python -m benchmarks.time_masters <gpfull|oafull> <problem> <dimension> <budget> <out.jsonl>
"""

# ruff: noqa
import json
import os
import sys
import time
import warnings

from benchmarks import baselines
from benchmarks import master_solvers as ms
from benchmarks import surrogate_master as sm
from benchmarks.problems import PROBLEMS

warnings.filterwarnings("ignore")
mode, name, dim, budget, out = (
    sys.argv[1],
    sys.argv[2],
    int(sys.argv[3]),
    int(sys.argv[4]),
    sys.argv[5],
)
sm.install_design(ms.COVERS)
if mode == "gpfull":
    sm.install("gp", "cut", 3.0)
ms.ignore_tolerances()

start, spent = time.time(), {"master": 0.0, "fit": 0.0, "calls": 0}
counter = []


def write(**row):
    c = counter[0]
    row = {
        "mode": mode,
        "problem": name,
        "dim": dim,
        "budget": budget,
        **row,
        "cost": int(c.cost(dim, True)),
        "best": float(c.best),
        "t": round(time.time() - start, 1),
        **{k: round(v, 1) for k, v in spent.items()},
    }
    with open(out, "a") as f:
        f.write(json.dumps(row) + "\n")


def timed(function, key):
    def call(*args, **kwargs):
        t = time.time()
        try:
            return function(*args, **kwargs)
        finally:
            spent[key] += time.time() - t

    return call


solve, fit, init = (
    sm.core.OuterApproximationOptimizer._solve_milp,
    sm.Surrogate.fit,
    baselines.BudgetedCounter.__init__,
)


def new_solve(self, *args, **kwargs):
    result = timed(solve, "master")(self, *args, **kwargs)
    spent["calls"] += 1
    write(
        boxes=len({tuple(a) for group in (args[1], args[9], args[11]) for a in group})
    )
    return result


def new_init(self, *args, **kwargs):
    init(self, *args, **kwargs)
    counter.append(self)


sm.core.OuterApproximationOptimizer._solve_milp = new_solve
sm.Surrogate.fit = timed(fit, "fit")
baselines.BudgetedCounter.__init__ = new_init
best, cost, before, _ = sm.run_polished(
    mode, PROBLEMS[name], dim, 101, budget, ms.SUB_ITER, ms.RESERVE
)
write(end=True, before_polish=float(before))
os._exit(0)

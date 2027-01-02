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
"""Look for the best known values: a long multistart, and a fine grid if separable.

Usage: ``reference.py <file> <problem>``.
"""

from __future__ import annotations

import json
import sys
import warnings
from logging import CRITICAL
from logging import disable
from pathlib import Path

import numpy as np
from benchmarks.integrated.constraints.methods import RHO
from benchmarks.integrated.constraints.methods import Counter
from benchmarks.integrated.constraints.methods import descend
from benchmarks.integrated.constraints.methods import multistart
from scipy.optimize import Bounds
from scipy.optimize import LinearConstraint
from scipy.optimize import milp
from scipy.optimize import nnls

POINTS = 300
BUDGET = {"dome_4": 30000}


def solve_grid(counter: Counter) -> dict:
    """Solve a separable problem over a grid, then run a descent."""
    n, m = counter.n, counter.m
    grid, base = (np.arange(POINTS) + 0.5) / POINTS, np.full(n, 0.5)
    values = counter.problem.values
    f0, g0 = values(base)
    f, g = np.zeros((n, POINTS)), np.zeros((m, n, POINTS))
    for j in range(n):
        for k, t in enumerate(grid):
            x = base.copy()
            x[j] = t
            fx, gx = values(x)
            f[j, k], g[:, j, k] = fx - f0, gx - g0
    one = np.repeat(np.eye(n), POINTS, axis=1)
    result = milp(
        f.ravel(),
        integrality=np.ones(n * POINTS),
        bounds=Bounds(0, 1),
        constraints=[
            LinearConstraint(one, 1, 1),
            LinearConstraint(g.reshape(m, -1), -np.inf, -g0),
        ],
        options={"time_limit": 50, "mip_rel_gap": 1e-5},
    )
    x = grid[result.x.reshape(n, POINTS).argmax(axis=1)]
    descend(counter, x)
    return {
        "grid": result.fun + f0,
        "bound": result.mip_dual_bound + f0,
        "polished": counter.best,
    }


def multipliers(counter: Counter) -> dict:
    """Return the active constraints and the sum of their multipliers at the best."""
    x = counter.x
    g = counter.problem.values(x)[1]
    df, dg = counter.problem.derivatives(x)
    active = g > -1e-5
    free = (x > 1e-6) & (x < 1 - 1e-6)
    weights = nnls(dg[active][:, free].T, -df[free])[0] if active.any() else [0.0]
    return {"active": int(active.sum()), "multipliers": float(np.sum(weights))}


if __name__ == "__main__":
    disable(CRITICAL)
    warnings.filterwarnings("ignore")
    name = sys.argv[2]
    counter = Counter(name, 10**9)
    row = {"problem": name}
    if "_a_" in name:
        row |= solve_grid(counter)
    counter.budget = counter.cost + BUDGET.get(name, 120000)
    multistart(counter, 1)
    row |= {"best": counter.best, **multipliers(counter), "x": counter.x.tolist()}
    row["enough"] = row["multipliers"] < RHO
    with Path(sys.argv[1]).open("a") as file:
        file.write(json.dumps(row) + "\n")
    del row["x"]
    print(row)

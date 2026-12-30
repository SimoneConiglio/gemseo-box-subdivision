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
"""Screen the trusses by local optimizations from random designs.

Usage: python -m benchmarks.structure.screen_truss <case> <first seed> <last seed>

The violation of the constraints is a variable, penalized in the objective, so that the
sub-problems of SLSQP always have a solution: min mass + rho s, g <= s, s >= 0.
"""

from __future__ import annotations

import json
import sys
import warnings
from functools import partial

import numpy as np
from scipy.optimize import minimize

from benchmarks.structure.truss import relaxed_dome
from benchmarks.structure.truss import truss_37
from benchmarks.structure.truss import truss_52

CASES = {
    "truss_37": truss_37,
    "truss_37_positive": lambda: truss_37(0.1, 3.0),
    "truss_52_diagonal": lambda: truss_52(True),
    "truss_52_radius": lambda: truss_52(False),
    **{f"dome_{s}": partial(relaxed_dome, s) for s in ("4", "2m", "2", "1")},
}
PENALTY = 1000.0
"""The mass, in kg, of a unit of relative violation."""

FEASIBLE = 1e-6


def descend(truss, u, iterations=1000, elastic=True):  # noqa: ANN001, ANN201
    """Return the mass, the largest constraint, the evaluations and the design."""
    known: dict = {}
    calls = [0]
    n = truss.n

    def f(z):  # noqa: ANN001, ANN202
        x = np.clip(z[:n], 0, 1)
        key = x.tobytes()
        if key not in known:
            known.clear()
            calls[0] += 1
            known[key] = truss(x)
        return known[key]

    scale = 100.0
    m = len(truss.limits)
    s0 = [max(0.0, f(np.asarray(u))[2].max())] if elastic else []
    extra = np.zeros(len(s0))
    rho = PENALTY / scale
    result = minimize(
        lambda z: f(z)[0] / scale + (rho * z[n] if elastic else 0.0),
        np.r_[u, s0],
        jac=lambda z: np.r_[f(z)[1] / scale, extra + rho],
        method="SLSQP",
        bounds=[(0, 1)] * n + [(0, None)] * len(s0),
        constraints={
            "type": "ineq",
            "fun": lambda z: (z[n] if elastic else 0.0) - f(z)[2],
            "jac": lambda z: np.c_[-f(z)[3], np.ones((m, len(s0)))],
        },
        options={"maxiter": iterations, "ftol": 1e-10},
    )
    x = np.clip(result.x[:n], 0, 1)
    cost = calls[0]
    mass, _, c, _ = truss(x)
    return mass, c.max(), cost, x


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    case, first, last = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    truss = CASES[case]()
    for seed in range(first, last):
        u = np.random.default_rng(seed).uniform(size=truss.n)
        mass, g, cost, x = descend(truss, u)
        record = {
            "case": case,
            "seed": seed,
            "mass": mass,
            "violation": g,
            "calls": cost,
            "frequencies": truss.frequencies.tolist(),
            "x": x.tolist(),
        }
        print(json.dumps(record), flush=True)

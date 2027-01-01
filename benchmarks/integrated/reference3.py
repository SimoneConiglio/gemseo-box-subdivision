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
"""Long multistarts for the optima which are not known: ``reference3.py <file>``.

Section 4 of ``PROTOCOL3.md``: 100 000 calls, after all the runs of the test.
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures import as_completed
from pathlib import Path

import numpy as np
from benchmarks.integrated import families
from scipy.optimize import minimize

CALLS = 100_000


def search(run: tuple) -> dict:
    """Return the best value of local searches from random points."""
    name, n, seed = run
    f, rng = families.build(*run), np.random.default_rng([seed, 1])
    calls, best = 0, np.inf
    while calls < CALLS:
        r = minimize(
            f,
            rng.uniform(f.low, f.high, n),
            jac=True,
            method="L-BFGS-B",
            bounds=[(f.low, f.high)] * n,
            options={"maxiter": 1000, "ftol": 1e-13, "gtol": 1e-9},
        )
        calls += 2 * r.nfev
        best = min(best, float(r.fun))
    row = {"v": "reference", "p": name, "n": n, "s": seed, "best": best}
    return row | {"h": [], "used": calls, "t": 0}


if __name__ == "__main__":
    out = Path(sys.argv[1])
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["p"], r["n"], r["s"]) for r in rows}
    runs = [r for r in families.RUNS if np.isnan(families.build(*r).optimum)]
    with ProcessPoolExecutor(4) as pool:
        for task in as_completed([pool.submit(search, r) for r in runs if r not in done]):
            with out.open("a") as file:
                file.write(json.dumps(task.result()) + "\n")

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
"""Local optima of the composite plate: local optimizations from random angles.

Usage: python benchmarks/structure/screen_fiber.py <starts> <cases>
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from fiber_plate import FiberPlate
from scipy.optimize import check_grad
from scipy.optimize import minimize

sys.path[:0] = [str(Path(__file__).parent)]

HALF = np.pi / 2
n_starts, cases = int(sys.argv[1]), sys.argv[2].split(",")
for case in cases:
    for patches in ((5, 2), (5, 4)):
        plate = FiberPlate(case, patches)
        rng = np.random.default_rng(0)
        x = rng.uniform(-HALF, HALF, plate.n)
        error = check_grad(
            lambda t, plate=plate: plate(t)[0], lambda t, plate=plate: plate(t)[1], x
        )
        error /= np.linalg.norm(plate(x)[1])
        for name, bounds in (("bounds", [(-HALF, HALF)] * plate.n), ("free", None)):
            rng = np.random.default_rng(1)
            runs = [
                minimize(
                    plate,
                    rng.uniform(-HALF, HALF, plate.n),
                    jac=True,
                    method="L-BFGS-B",
                    bounds=bounds,
                    options={"maxiter": 500, "ftol": 1e-12, "gtol": 1e-8},
                )
                for _ in range(n_starts)
            ]
            f = np.sort([r.fun for r in runs])
            gap = 100 * (f / f[0] - 1)
            print(
                f"{case:4s}{plate.n:3d} angles {name:7s} gradient error {error:.0e} "
                f"best {f[0]:.5g} gaps (%) 10/50/90/max "
                + " ".join(f"{v:.1f}" for v in np.percentile(gap, (10, 50, 90, 100)))
                + f" within 0.1 %: {(gap < 0.1).mean():.0%}, distinct values "
                f"{1 + (np.diff(f) > 1e-5 * f[0]).sum()}, "
                f"analyses {np.median([r.nfev for r in runs]):.0f}",
                flush=True,
            )

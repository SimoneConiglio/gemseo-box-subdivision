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
"""Local optima of the beam: local optimizations from random heights.

Usage: python benchmarks/structure/screen_beam.py <starts> <cases>
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from harmonic_beam import HarmonicBeam
from scipy.optimize import approx_fprime
from scipy.optimize import minimize

sys.path[:0] = [str(Path(__file__).parent)]

n_starts, cases = int(sys.argv[1]), sys.argv[2].split(",")
for case in cases:
    for n in (10, 20):
        for frequency in (1.5, 3.0, 6.0):
            beam = HarmonicBeam(case, n, frequency)
            rng = np.random.default_rng(0)
            x = rng.uniform(size=n)
            numerical = approx_fprime(x, lambda t, beam=beam: beam(t)[0], 1e-6)
            error = np.linalg.norm(numerical - beam(x)[1]) / np.linalg.norm(numerical)
            runs = [
                minimize(
                    beam,
                    rng.uniform(size=n),
                    jac=True,
                    method="L-BFGS-B",
                    bounds=[(0, 1)] * n,
                    options={"maxiter": 500, "ftol": 1e-12, "gtol": 1e-7},
                )
                for _ in range(n_starts)
            ]
            f = np.sort([r.fun for r in runs])
            gap = 100 * (np.exp(f - f[0]) - 1)
            print(
                f"{case:8s}{n:3d} segments, frequency {frequency}: gradient error "
                f"{error:.0e}, amplitude {np.exp(f[0]):.4g}, gaps (%) 10/50/90/max "
                + " ".join(f"{v:.1f}" for v in np.percentile(gap, (10, 50, 90, 100)))
                + f", within 0.1 %: {(gap < 0.1).mean():.0%}, distinct values "
                f"{1 + (np.diff(f) > 1e-5).sum()}, "
                f"analyses {np.median([r.nfev for r in runs]):.0f}",
                flush=True,
            )

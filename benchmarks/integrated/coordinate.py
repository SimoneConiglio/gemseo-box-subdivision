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
"""A global search one variable at a time, the natural rival on sums of functions.

A cycle visits the variables in a random order. The interval of a variable is sampled at
``m`` evenly spaced points with a random offset, the others being fixed; the best sample is
refined between its neighbours by the bounded method of Brent, and kept if it is better than
the current point. SLSQP then descends in all the variables. After two cycles without any
improvement the search starts again from a random point.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.optimize import minimize
from scipy.optimize import minimize_scalar

if TYPE_CHECKING:
    from collections.abc import Callable

REFINEMENT = 10
"""The iterations of the refinement in one variable."""


def search(
    objective: Callable,
    gradient: Callable,
    low: float,
    high: float,
    start: np.ndarray,
    seed: int,
    m: int,
) -> None:
    """Search until the objective raises an exception."""
    rng, n, width = np.random.default_rng(seed), start.size, high - low
    x, idle = np.array(start, float), 0
    f = objective(x)
    while True:
        before = f
        for i in rng.permutation(n):

            def line(t: float, i: int = i) -> float:
                point = x.copy()
                point[i] = t
                return objective(point)

            samples = low + width * (np.arange(m) + rng.uniform()) / m
            k = int(np.argmin([line(t) for t in samples]))
            bounds = (
                max(low, samples[k] - width / m),
                min(high, samples[k] + width / m),
            )
            result = minimize_scalar(
                line,
                bounds=bounds,
                method="bounded",
                options={"maxiter": REFINEMENT},
            )
            if result.fun < f:
                x[i], f = result.x, result.fun
        result = minimize(
            objective,
            x,
            jac=gradient,
            method="SLSQP",
            bounds=[(low, high)] * n,
            options={"maxiter": 200, "ftol": 1e-12},
        )
        if result.fun < f:
            x, f = np.clip(result.x, low, high), float(result.fun)
        idle = 0 if f < before - 1e-9 * max(1, abs(before)) else idle + 1
        if idle == 2:  # noqa: PLR2004
            x, idle = rng.uniform(low, high, n), 0
            f = objective(x)

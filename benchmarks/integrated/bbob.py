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
"""The noiseless functions of BBOB, never used to develop the method.

A problem is named ``bbob_f<function>_i<instance>``. An instance sets the shift, the
rotation and the optimal value. The values come from COCO (``coco-experiment``), which
gives no gradient: it is computed by central differences and charged as one call, as
the gradients of the other problems.

The step ellipsoid (function 7) is piecewise constant, so that its gradient is null
almost everywhere; it is excluded for every method.
"""

from __future__ import annotations

from functools import cache
from functools import partial
from typing import Any

from numpy import array
from numpy import ndarray
from numpy import zeros

from benchmarks.problems import PROBLEMS
from benchmarks.problems import Problem

FUNCTIONS = tuple(k for k in range(1, 25) if k != 7)
"""The functions, by number."""

GROUPS = {
    "separable": (1, 2, 3, 4, 5),
    "moderate conditioning": (6, 8, 9),
    "high conditioning, unimodal": (10, 11, 12, 13, 14),
    "multimodal, adequate structure": (15, 16, 17, 18, 19),
    "multimodal, weak structure": (20, 21, 22, 23, 24),
}
"""The groups of functions defined by COCO."""

STEP = 1e-5
"""The step of the central differences; the domain is [-5, 5]."""


@cache
def _suite() -> Any:
    import cocoex  # noqa: PLC0415

    return cocoex.Suite("bbob", "instances: 1-100", "dimensions: 10,20")


@cache
def _function(function: int, instance: int, n: int) -> Any:
    return _suite().get_problem_by_function_dimension_instance(function, n, instance)


def value(function: int, instance: int, x: ndarray) -> float:
    """Return the objective."""
    return float(_function(function, instance, x.size)(x))


def gradient(function: int, instance: int, x: ndarray) -> ndarray:
    """Return the gradient by central differences."""
    f = _function(function, instance, x.size)
    x = array(x, dtype=float)
    result = zeros(x.size)
    for j in range(x.size):
        up, down = x.copy(), x.copy()
        up[j] += STEP
        down[j] -= STEP
        result[j] = (f(up) - f(down)) / (up[j] - down[j])
    return result


def optimum(function: int, instance: int, n: int) -> float:
    """Return the global minimum."""
    return float(_function(function, instance, n)._best_value)


def register(instances: range) -> None:
    """Add the instances to the benchmark problems."""
    for k in FUNCTIONS:
        for i in instances:
            name = f"bbob_f{k}_i{i}"
            PROBLEMS[name] = Problem(
                name,
                partial(value, k, i),
                partial(gradient, k, i),
                -5.0,
                5.0,
                partial(optimum, k, i),
            )

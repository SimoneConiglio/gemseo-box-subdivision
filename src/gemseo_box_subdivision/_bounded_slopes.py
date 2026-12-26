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
r"""Bound the extrapolation of the slopes of the cuts to the adjacent intervals.

The post-optimal slope of a cut built at the box $\alpha^{(i)}$, in the interval
$k'$ of the component $j$, is the derivative of the optimum with respect to
the bounds of the box times the bounds of that interval,

$$s^{(i)}_{j,k'} = g_j\,\bigl[(1 - \xi_j)\,l_{j,k'} + \xi_j\,u_{j,k'}\bigr],$$

so that the cut predicts, at a box which selects the interval $k'$ instead of
$k$, the first-order change $g_j\,(x_{j,k'} - x_{j,k})$ of the optimum: a
derivative taken at a point is extrapolated over the whole range of the
component. With two intervals per variable, only the adjacent interval exists;
with more, the farthest intervals receive the largest predicted changes, which a
local derivative does not support, and the master is drawn to them.

Within :func:`extrapolation` with the mode ``"adjacent"``, the slope of every
interval beyond the adjacent ones is replaced, before the adaptive repair, by the
slope of the adjacent interval on the same side: the cut keeps its first-order
prediction at the adjacent boxes and extends it as a constant beyond them. With
the mode ``"linear"``, the slopes are those of the post-optimal analysis.

The intervals of a component are taken in the order of the one-hot vector, which
is their order along the component for a flat subdivision; a multi-resolution
encoding does not have this order and is left linear by the scenario.
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING
from typing import Any

from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import argmax
from numpy import asarray
from numpy import ndarray
from numpy import shape

if TYPE_CHECKING:
    from collections.abc import Iterator
    from collections.abc import Sequence

MODES = ("adjacent", "linear")
"""The extrapolations of the slopes, bounded to the adjacent intervals or not."""

_mode = "linear"
"""The extrapolation of the run in progress."""


def one_hot_blocks(optimizer: Any) -> list[int]:
    """Return the number of intervals of each one-hot group, in the order of alpha.

    Args:
        optimizer: The outer approximation of the master.

    Returns:
        The size of each group.
    """
    return [
        optimizer.n_catalogues[name]
        for name in optimizer.design_space.variable_names
        if not optimizer.design_space.hypercube[name]
        for _ in range(optimizer.n_members[name])
    ]


def bounded(slope: ndarray, alpha: ndarray, blocks: Sequence[int]) -> ndarray:
    """Return a slope extrapolated as a constant beyond the adjacent intervals.

    Args:
        slope: The slope of a cut.
        alpha: The box at which the cut is built.
        blocks: The number of intervals of each one-hot group.

    Returns:
        The slope, whose entries beyond the intervals adjacent to that of
        ``alpha`` are those of the adjacent interval on the same side.
    """
    output = asarray(slope, dtype=float).ravel().copy()
    alpha = asarray(alpha, dtype=float).ravel()
    start = 0
    for size in blocks:
        selected = int(argmax(alpha[start : start + size]))
        for interval in range(size):
            if interval > selected + 1:
                output[start + interval] = output[start + selected + 1]
            elif interval < selected - 1:
                output[start + interval] = output[start + selected - 1]
        start += size
    return output.reshape(shape(slope))


def _bounding(method: Any) -> Any:
    """Return the solve of the mixed-integer program with the slopes bounded.

    Args:
        method: The solve to call with the bounded slopes.

    Returns:
        The solve.
    """

    def solve(self: OuterApproximationOptimizer, *args: Any, **kwargs: Any) -> Any:
        if _mode == "linear" or not len(args[1]):
            return method(self, *args, **kwargs)
        blocks = one_hot_blocks(self)
        if sum(blocks) != asarray(args[1][0]).size:
            return method(self, *args, **kwargs)
        args = list(args)
        # The slopes of the feasible cuts, then those of the infeasible ones,
        # each with the boxes at which they are built.
        args[0] = [bounded(s, a, blocks) for s, a in zip(args[0], args[1], strict=True)]
        args[10] = [
            bounded(s, a, blocks) for s, a in zip(args[10], args[11], strict=True)
        ]
        return method(self, *args, **kwargs)

    return solve


@contextmanager
def extrapolation(mode: str) -> Iterator[None]:
    """Extrapolate the slopes of the cuts as ``mode`` says within the context.

    Args:
        mode: One of :data:`MODES`.

    Yields:
        Nothing.

    Raises:
        ValueError: When the mode is unknown.
    """
    global _mode  # noqa: PLW0603
    if mode not in MODES:
        msg = f"The slope extrapolation must be one of {list(MODES)}; got {mode!r}."
        raise ValueError(msg)

    previous, _mode = _mode, mode
    method = OuterApproximationOptimizer._solve_milp
    OuterApproximationOptimizer._solve_milp = _bounding(method)
    try:
        yield
    finally:
        _mode = previous
        OuterApproximationOptimizer._solve_milp = method

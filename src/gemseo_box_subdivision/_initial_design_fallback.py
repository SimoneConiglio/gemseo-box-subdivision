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
"""Keep the distinct boxes of the initial design where no other one is found.

The master draws its initial boxes by a Latin hypercube over the box indices,
which can draw the same box twice. It then replaces each repeated box by the
solution of a mixed-integer problem excluding the boxes already drawn, within
the trust region around the starting box, and fails with a :class:`TypeError`
when that problem has no solution: when the trust region holds fewer boxes than
the design asks for. The initial design then keeps the distinct boxes found so
far, fewer than asked for. A design whose problems all have a solution is
unchanged, and only within :func:`installed`.
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING
from typing import Any

from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import array

if TYPE_CHECKING:
    from collections.abc import Iterator

    from numpy import ndarray

_original = OuterApproximationOptimizer.build_doe
"""The construction of the initial design of the master."""

_depth = 0
"""How many :func:`installed` contexts are open."""


def build_doe(
    self: OuterApproximationOptimizer,
    n: int,
    algorithm: str = "lhs",
    x0: ndarray | None = None,
) -> ndarray:
    """Build the initial design, keeping the distinct boxes where no other is found.

    Args:
        self: The master.
        n: The number of boxes asked for.
        algorithm: The name of the algorithm drawing the boxes.
        x0: The starting box.

    Returns:
        The distinct boxes of the initial design, one per row.
    """
    solve = self._solve_milp

    def solve_or_repeat(*args: Any) -> Any:
        """Solve the problem, or return the starting box if it has no solution."""
        solution = solve(*args)
        return (x0, None, False) if solution is None else solution

    own = vars(self).get("_solve_milp")
    self._solve_milp = solve_or_repeat
    try:
        design = _original(self, n, algorithm, x0)
    finally:
        if own is None:
            del self._solve_milp
        else:
            self._solve_milp = own
    rows = {tuple(row): row for row in design.tolist()}
    return array(list(rows.values()))


@contextmanager
def installed() -> Iterator[None]:
    """Make the master build its initial design with :func:`build_doe`.

    The contexts nest: the original method is restored when the outermost one
    closes.

    Yields:
        Nothing.
    """
    global _depth  # noqa: PLW0603
    if not _depth:
        OuterApproximationOptimizer.build_doe = build_doe
    _depth += 1
    try:
        yield
    finally:
        _depth -= 1
        if not _depth:
            OuterApproximationOptimizer.build_doe = _original

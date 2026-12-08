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
"""Fall back to another SVD driver where the least squares of the master fail.

The adaptive convexification of the master solves, with
:func:`numpy.linalg.lstsq`, a least-squares problem whose matrix is the Gram
matrix of differences of binary designs: symmetric, with integer entries, and
rank-deficient. LAPACK's ``gelsd``, the divide-and-conquer SVD behind
:func:`numpy.linalg.lstsq`, can fail to converge on such a matrix, although it
is finite and well scaled, which ends the optimization with a
:class:`numpy.linalg.LinAlgError`. ``gelss``, the plain SVD, computes the same
minimum-norm solution; it is used only where ``gelsd`` fails, so that a solve
that succeeds is unchanged, and only within :func:`installed`.
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import TYPE_CHECKING
from typing import Any

import scipy.linalg
from gemseo_bilevel_outer_approximation.algos.opt.core import (
    outer_approximation_optimizer as core,
)
from numpy import finfo
from numpy import shape
from numpy.linalg import LinAlgError
from numpy.linalg import lstsq as _numpy_lstsq

if TYPE_CHECKING:
    from collections.abc import Iterator


def lstsq(a: Any, b: Any, rcond: float | None = None) -> tuple:
    """Solve a least-squares problem, with ``gelss`` where ``gelsd`` fails.

    Args:
        a: The matrix.
        b: The right-hand side.
        rcond: The cut-off ratio of the small singular values.

    Returns:
        The solution, the residuals, the rank and the singular values.
    """
    try:
        return _numpy_lstsq(a, b, rcond=rcond)
    except LinAlgError:
        # The cut-off of NumPy, which SciPy does not take by default.
        cond = finfo(float).eps * max(shape(a)) if rcond is None else rcond
        return scipy.linalg.lstsq(a, b, cond=cond, lapack_driver="gelss")


_original = core.lstsq
"""The least squares of the master."""

_depth = 0
"""How many :func:`installed` contexts are open."""


@contextmanager
def installed() -> Iterator[None]:
    """Make the master solve its least squares with :func:`lstsq` in the context.

    The contexts nest: the original function is restored when the outermost
    one closes.

    Yields:
        Nothing.
    """
    global _depth  # noqa: PLW0603
    if not _depth:
        core.lstsq = lstsq
    _depth += 1
    try:
        yield
    finally:
        _depth -= 1
        if not _depth:
            core.lstsq = _original

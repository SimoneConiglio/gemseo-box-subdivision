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
"""Make the solves of HiGHS through SciPy bounded and well conditioned.

Three things go wrong when the master solves its mixed-integer problems with
HiGHS through :func:`scipy.optimize.milp`, and are corrected around that call,
within :func:`installed` only:

Negligible coefficients
: A cut multiplies the slope of the objective by differences of one-hot
  encodings, and where the gradient vanishes to rounding error, as near the
  minimizer of the Griewank function, its coefficients fall to
  $10^{-15}$--$10^{-7}$ beside others of order one. HiGHS ignores those below
  $10^{-9}$ and keeps the others, and its root linear problem can then stall:
  millions of simplex iterations without a node, which no node limit stops. Each
  coefficient below :data:`RELATIVE_TOLERANCE` times the largest one of its row
  is therefore set to zero.

The time limit
: The master passes its time limit under ``milp_time_limit``, which
  :func:`scipy.optimize.milp` does not read; it is passed as ``time_limit``. A
  solve stopped at that limit is reported by a warning.

The node limit
: HiGHS ends a solve stopped at its node limit with the model status
  ``kSolutionLimit``, code 16, which :func:`scipy.optimize.milp` does not
  recognize: it returns the status 4, *other*, although it holds the best
  solution found, and the master ends the run on it. Such a result is given the
  status 1, *iteration or time limit reached*, which the master accepts.
"""

from __future__ import annotations

import logging
import re
from contextlib import contextmanager
from typing import TYPE_CHECKING
from typing import Any

from gemseo.algos.opt.scipy_milp import scipy_milp as _gemseo_milp
from numpy import abs as np_abs
from numpy import arange
from numpy import asarray
from numpy import diff
from numpy import maximum
from numpy import repeat
from numpy import where
from numpy import zeros
from scipy.optimize import LinearConstraint
from scipy.sparse import csr_array
from scipy.sparse import issparse

if TYPE_CHECKING:
    from collections.abc import Iterator

RELATIVE_TOLERANCE = 1e-6
"""The ratio to the largest coefficient of its row below which one is zero."""

LOGGER = logging.getLogger(__name__)

_SOLUTION_LIMIT = re.compile(r"HiGHS\s+Status\s+16\b", re.IGNORECASE)
"""What the message of a solve stopped at the node limit matches.

SciPy writes the code of a status it does not recognize into its message; the
pattern tolerates changes of case and spacing, not of the code.
"""

_TIME_LIMIT = re.compile(r"HiGHS\s+Status\s+13\b", re.IGNORECASE)
"""What the message of a solve stopped at its time limit matches."""

_milp = _gemseo_milp.milp


def drop_negligible(constraint: LinearConstraint) -> LinearConstraint:
    """Return a linear constraint without its negligible coefficients.

    Args:
        constraint: The constraint.

    Returns:
        The constraint, each coefficient below :data:`RELATIVE_TOLERANCE` times
        the largest one of its row set to zero.
    """
    if issparse(constraint.A):
        # Sparse stays sparse: only the stored coefficients are compared.
        matrix = csr_array(constraint.A, dtype=float, copy=True)
        if not matrix.nnz:
            return constraint

        rows = repeat(arange(matrix.shape[0]), diff(matrix.indptr))
        magnitude = np_abs(matrix.data)
        row_max = zeros(matrix.shape[0])
        maximum.at(row_max, rows, magnitude)
        matrix.data[magnitude < RELATIVE_TOLERANCE * row_max[rows]] = 0.0
        matrix.eliminate_zeros()
    else:
        matrix = asarray(constraint.A, dtype=float)
        if matrix.ndim < 2 or not matrix.size:  # noqa: PLR2004
            return constraint

        magnitude = np_abs(matrix)
        threshold = RELATIVE_TOLERANCE * magnitude.max(axis=1, keepdims=True)
        matrix = where(magnitude < threshold, 0.0, matrix)

    return LinearConstraint(
        matrix, constraint.lb, constraint.ub, keep_feasible=constraint.keep_feasible
    )


def milp(*args: Any, **kwargs: Any) -> Any:
    """Solve a mixed-integer problem with the corrections of this module.

    Args:
        *args: The positional arguments of :func:`scipy.optimize.milp`.
        **kwargs: Its keyword arguments.

    Returns:
        Its result, with the status 1 where HiGHS stopped at its node limit
        with a solution.
    """
    constraints = kwargs.get("constraints")
    if constraints:
        kwargs["constraints"] = [drop_negligible(c) for c in constraints]

    options = dict(kwargs.get("options") or {})
    time_limit = options.pop("milp_time_limit", None)
    if time_limit:
        options["time_limit"] = float(time_limit)
    if "options" in kwargs:
        kwargs["options"] = options

    result = _milp(*args, **kwargs)
    if (
        result.status == 4  # noqa: PLR2004
        and result.x is not None
        and _SOLUTION_LIMIT.search(str(result.message))
    ):
        result.status = 1
        result.success = False
    elif time_limit and _TIME_LIMIT.search(str(result.message)):
        LOGGER.warning(
            "HiGHS stopped the master at its time limit of %s s, %s a solution.",
            time_limit,
            "with" if result.x is not None else "without",
        )

    return result


_depth = 0
"""How many :func:`installed` contexts are open."""


@contextmanager
def installed() -> Iterator[None]:
    """Route the MILP solves of GEMSEO through :func:`milp` within the context.

    The contexts nest: the original function is restored when the outermost
    one closes, so that the corrections never outlive the runs that asked for
    them.

    Yields:
        Nothing.
    """
    global _depth  # noqa: PLW0603
    if not _depth:
        _gemseo_milp.milp = milp
    _depth += 1
    try:
        yield
    finally:
        _depth -= 1
        if not _depth:
            _gemseo_milp.milp = _milp

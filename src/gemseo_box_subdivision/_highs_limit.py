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
HiGHS through :func:`scipy.optimize.milp`, and are corrected around that call:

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
  :func:`scipy.optimize.milp` does not read; it is passed as ``time_limit``.

The node limit
: HiGHS ends a solve stopped at its node limit with the model status
  ``kSolutionLimit``, code 16, which :func:`scipy.optimize.milp` does not
  recognize: it returns the status 4, *other*, although it holds the best
  solution found, and the master ends the run on it. Such a result is given the
  status 1, *iteration or time limit reached*, which the master accepts.
"""

from __future__ import annotations

from typing import Any

from gemseo.algos.opt.scipy_milp import scipy_milp as _gemseo_milp
from numpy import abs as np_abs
from numpy import asarray
from numpy import where
from scipy.optimize import LinearConstraint
from scipy.sparse import issparse

RELATIVE_TOLERANCE = 1e-6
"""The ratio to the largest coefficient of its row below which one is zero."""

_SOLUTION_LIMIT = "HiGHS Status 16"
"""What the message of a solve stopped at the node limit contains."""

_milp = _gemseo_milp.milp


def drop_negligible(constraint: LinearConstraint) -> LinearConstraint:
    """Return a linear constraint without its negligible coefficients.

    Args:
        constraint: The constraint.

    Returns:
        The constraint, each coefficient below :data:`RELATIVE_TOLERANCE` times
        the largest one of its row set to zero.
    """
    matrix = (
        constraint.A.toarray()
        if issparse(constraint.A)
        else asarray(constraint.A, dtype=float)
    )
    if matrix.ndim < 2 or not matrix.size:  # noqa: PLR2004
        return constraint

    magnitude = np_abs(matrix)
    threshold = RELATIVE_TOLERANCE * magnitude.max(axis=1, keepdims=True)
    return LinearConstraint(
        where(magnitude < threshold, 0.0, matrix),
        constraint.lb,
        constraint.ub,
        keep_feasible=constraint.keep_feasible,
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
        and _SOLUTION_LIMIT in str(result.message)
    ):
        result.status = 1
        result.success = False

    return result


_gemseo_milp.milp = milp

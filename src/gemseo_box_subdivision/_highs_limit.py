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
"""Read a solve of HiGHS stopped at its node limit as a limit reached.

HiGHS ends a mixed-integer solve stopped at its node limit with the model status
``kSolutionLimit``, code 16, which :func:`scipy.optimize.milp` does not
recognize: it returns the status 4, *other*, even though it holds the best
solution found. The master accepts the status 1, *iteration or time limit
reached*, with that solution, and rejects the status 4, which ends the run. A
status 4 with a solution and the HiGHS status 16 is therefore given the status 1.
"""

from __future__ import annotations

from typing import Any

from gemseo.algos.opt.scipy_milp import scipy_milp as _gemseo_milp

_SOLUTION_LIMIT = "HiGHS Status 16"
"""What the message of a solve stopped at the node limit contains."""

_milp = _gemseo_milp.milp


def milp(*args: Any, **kwargs: Any) -> Any:
    """Solve a mixed-integer problem, a stop at the node limit being a limit.

    Args:
        *args: The positional arguments of :func:`scipy.optimize.milp`.
        **kwargs: Its keyword arguments.

    Returns:
        Its result, with the status 1 where HiGHS stopped at its node limit
        with a solution.
    """
    result = _milp(*args, **kwargs)
    if result.status == 4 and result.x is not None and _SOLUTION_LIMIT in str(
        result.message
    ):
        result.status = 1
        result.success = False

    return result


_gemseo_milp.milp = milp

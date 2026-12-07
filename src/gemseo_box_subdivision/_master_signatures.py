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
"""The private interface of the master that the patches of this package rely on.

The sweep driver and the Euclidean trust region wrap private methods of
:class:`.OuterApproximationOptimizer` and read some of their arguments by
position. Those methods are not part of the public interface of the master and
may change between its versions without notice, so their signatures are checked
before any of them is patched: a master whose methods no longer match is refused
with an explicit error, rather than solved with arguments read at the wrong
positions.
"""

from __future__ import annotations

from inspect import signature
from typing import TYPE_CHECKING

from gemseo_bilevel_outer_approximation.algos.opt.core import (
    outer_approximation_optimizer as core,
)

if TYPE_CHECKING:
    from collections.abc import Iterable

_MILP_ARGUMENTS = (
    "self",
    "slopes_hist",
    "alpha_hist",
    "fopt_hist",
    "ineq_constr_alpha",
    "ineq_constraint_violation_hist",
    "ineq_constraint_violation_jac_hist",
    "eq_constr_alpha",
    "eq_constraint_violation_hist",
    "eq_constraint_violation_jac_hist",
    "eliminated_alpha",
    "infeasible_slopes_hist",
    "infeasible_alpha_hist",
    "infeasible_fopt_hist",
    "retained_alpha",
)
"""The arguments shared by the mixed-integer problems of the master."""

EXPECTED = {
    "_solve_milp": (*_MILP_ARGUMENTS, "current_step"),
    "_build_milp_problem": (*_MILP_ARGUMENTS, "current_step"),
    "_build_relaxed_milp_problem": _MILP_ARGUMENTS,
    "_OuterApproximationOptimizer__iterate": ("self", "alpha0"),
    "_OuterApproximationOptimizer__decrease_step_size": ("self",),
    "_OuterApproximationOptimizer__increase_step_size": ("self",),
    "_OuterApproximationOptimizer__check_trust_region_border": (
        "self",
        "alpha",
        "alphaold",
    ),
    "_OuterApproximationOptimizer__apply_weights": ("self", "alpha"),
}
"""The parameters of each private method patched, as version 0.1 defines them."""

_OWNER = "OuterApproximationOptimizer."
"""The start of the qualified name of a method of the master itself."""


def check_master_signatures(names: Iterable[str]) -> None:
    """Check that the master has the private methods patched, as expected.

    A method already replaced by a wrapper, of this package or of a test, is
    not checked: only the master's own methods are.

    Args:
        names: The names of the methods, keys of :data:`.EXPECTED`.

    Raises:
        RuntimeError: When a method is missing or has other parameters.
    """
    for name in names:
        method = getattr(core.OuterApproximationOptimizer, name, None)
        if method is None:
            msg = (
                f"The master has no method {name}; this version of "
                "gemseo-bilevel-outer-approximation is not supported."
            )
            raise RuntimeError(msg)

        if not getattr(method, "__qualname__", "").startswith(_OWNER):
            continue

        parameters = tuple(signature(method).parameters)
        if parameters != EXPECTED[name]:
            msg = (
                f"The method {name} of the master takes {parameters}, not "
                f"{EXPECTED[name]}; this version of "
                "gemseo-bilevel-outer-approximation is not supported."
            )
            raise RuntimeError(msg)

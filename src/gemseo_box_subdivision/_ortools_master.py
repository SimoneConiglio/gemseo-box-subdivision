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
"""Make the solves of CBC through OR-Tools exact and robust.

Two things go wrong when the master solves its mixed-integer problems with CBC
through the OR-Tools library of ``gemseo-bilevel-outer-approximation``, and are
corrected around that solve, within :func:`installed` only:

The integrality of the variables
: The library declares a variable integer when its current value is a whole
  number, and the epigraph variable of the master starts at the best value
  found. Once that value is a whole number, such as the minimum $0$ of the
  Rastrigin and Griewank functions, the epigraph variable is integer and the
  lower bound of the master is rounded up. Each variable is given the type of
  its design space instead.

Negligible coefficients
: As for HiGHS (:mod:`._highs_limit`), the cuts have coefficients of
  $10^{-16}$--$10^{-7}$ where the gradient vanishes to rounding error, beside
  others of order one, and CBC can then throw an uncaught ``CoinError``, which
  aborts the process. Each coefficient below
  :data:`._highs_limit.RELATIVE_TOLERANCE` times the largest one of its row is
  set to zero.
"""

from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
from typing import TYPE_CHECKING
from typing import Any

from gemseo_bilevel_outer_approximation.algos.opt.ortools_milp import (
    ortools_milp as _ortools_milp,
)
from ortools.linear_solver import pywraplp

from gemseo_box_subdivision._highs_limit import RELATIVE_TOLERANCE

if TYPE_CHECKING:
    from collections.abc import Iterator

    from gemseo.algos.optimization_problem import OptimizationProblem

_run = _ortools_milp.OrtoolsMILP._run
_solve = pywraplp.Solver.Solve

_integer: ContextVar[list[bool] | None] = ContextVar("_integer", default=None)
"""Whether each variable of the problem being solved is integer."""


def integrality(problem: OptimizationProblem) -> list[bool]:
    """Return whether each design variable of a problem is integer.

    Args:
        problem: The problem.

    Returns:
        Whether each component of the design vector is integer.
    """
    space = problem.design_space
    integer = space.DesignVariableType.INTEGER
    return [
        space.variable_types[name] == integer
        for name in space.variable_names
        for _ in range(space.variable_sizes[name])
    ]


def drop_negligible(solver: pywraplp.Solver) -> None:
    """Set to zero the negligible coefficients of the constraints of a solver.

    Args:
        solver: The solver.
    """
    variables = solver.variables()
    for constraint in solver.constraints():
        coefficients = [constraint.GetCoefficient(v) for v in variables]
        threshold = RELATIVE_TOLERANCE * max(map(abs, coefficients), default=0.0)
        for variable, coefficient in zip(variables, coefficients, strict=True):
            if coefficient and abs(coefficient) < threshold:
                constraint.SetCoefficient(variable, 0.0)


def solve(solver: pywraplp.Solver, *args: Any) -> int:
    """Solve a problem of the master with the corrections of this module.

    Args:
        solver: The solver.
        *args: The arguments of :meth:`pywraplp.Solver.Solve`.

    Returns:
        The status of the solve.
    """
    integer = _integer.get()
    if integer is not None:
        variables = solver.variables()
        if len(variables) == len(integer):
            for variable, is_integer in zip(variables, integer, strict=True):
                variable.SetInteger(is_integer)
        drop_negligible(solver)

    return _solve(solver, *args)


def run(library: Any, problem: OptimizationProblem, **settings: Any) -> Any:
    """Run the OR-Tools library with the types of the design space.

    Args:
        library: The library.
        problem: The problem.
        **settings: The settings of the run.

    Returns:
        The result of the run.
    """
    token = _integer.set(integrality(problem))
    try:
        return _run(library, problem, **settings)
    finally:
        _integer.reset(token)


_depth = 0
"""How many :func:`installed` contexts are open."""


@contextmanager
def installed() -> Iterator[None]:
    """Apply the corrections of this module within the context.

    The contexts nest: the original functions are restored when the outermost
    one closes.

    Yields:
        Nothing.
    """
    global _depth  # noqa: PLW0603
    if not _depth:
        _ortools_milp.OrtoolsMILP._run = run
        pywraplp.Solver.Solve = solve
    _depth += 1
    try:
        yield
    finally:
        _depth -= 1
        if not _depth:
            _ortools_milp.OrtoolsMILP._run = _run
            pywraplp.Solver.Solve = _solve

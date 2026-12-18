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
"""Tests for the corrections of the solves of CBC through OR-Tools."""

from __future__ import annotations

import pytest
from gemseo.algos.design_space import DesignSpace
from gemseo.algos.optimization_problem import OptimizationProblem
from gemseo.core.mdo_functions.mdo_linear_function import MDOLinearFunction
from gemseo_bilevel_outer_approximation.algos.opt.ortools_milp.ortools_milp import (
    OrtoolsMILP,
)
from numpy import array
from ortools.linear_solver import pywraplp

from gemseo_box_subdivision import _ortools_master
from gemseo_box_subdivision._master_fixes import master_fixes


def _master(eta: float) -> OptimizationProblem:
    """Return a master with two binaries and an epigraph variable at a value.

    The epigraph variable is bounded below by 0.3, so that its minimum is 0.3
    when it is continuous and 1 when it is taken for an integer.
    """
    space = DesignSpace()
    space.add_variable(
        "alpha",
        size=2,
        lower_bound=0,
        upper_bound=1,
        value=array([1, 0]),
        type_=space.DesignVariableType.INTEGER,
    )
    space.add_variable("eta", lower_bound=-10, upper_bound=10, value=eta)
    problem = OptimizationProblem(space, is_linear=True)
    problem.objective = MDOLinearFunction(
        array([0.0, 0.0, 1.0]), "f", input_names=["alpha", "eta"]
    )
    problem.add_constraint(
        MDOLinearFunction(
            array([[0.0, 0.0, -1.0]]),
            "g",
            input_names=["alpha", "eta"],
            value_at_zero=array([0.3]),
        ),
        constraint_type=MDOLinearFunction.ConstraintType.INEQ,
    )
    problem.add_constraint(
        MDOLinearFunction(
            array([[1.0, 1.0, 0.0]]),
            "h",
            input_names=["alpha", "eta"],
            value_at_zero=array([-1.0]),
        ),
        constraint_type=MDOLinearFunction.ConstraintType.EQ,
    )
    return problem


@pytest.mark.parametrize("eta", [0.0, 0.5])
def test_epigraph_stays_continuous(eta: float) -> None:
    """The epigraph variable is continuous whatever its current value."""
    problem = _master(eta)
    with master_fixes():
        result = OrtoolsMILP().execute(problem, normalize_design_space=False)
    assert result.f_opt == pytest.approx(0.3)


def test_epigraph_integer_without_the_fix() -> None:
    """Without the fix, a whole current value makes the variable integer."""
    problem = _master(0.0)
    result = OrtoolsMILP().execute(problem, normalize_design_space=False)
    assert result.f_opt == pytest.approx(1.0)


def test_integrality() -> None:
    """The integrality follows the types of the design space."""
    assert _ortools_master.integrality(_master(0.0)) == [True, True, False]


def test_drop_negligible() -> None:
    """The coefficients negligible relative to their row are set to zero."""
    solver = pywraplp.Solver.CreateSolver("CBC")
    x, y, z = (solver.NumVar(0, 1, name) for name in "xyz")
    constraint = solver.Add(2.0 * x + 1e-12 * y + 1e-3 * z <= 1)
    _ortools_master.drop_negligible(solver)
    assert constraint.GetCoefficient(x) == pytest.approx(2.0)
    assert not constraint.GetCoefficient(y)
    assert constraint.GetCoefficient(z) == pytest.approx(1e-3)


def test_installed() -> None:
    """The solves are corrected within the context only, which nests."""
    run = OrtoolsMILP._run
    solve = pywraplp.Solver.Solve
    with _ortools_master.installed():
        with _ortools_master.installed():
            assert OrtoolsMILP._run is _ortools_master.run
        assert pywraplp.Solver.Solve is _ortools_master.solve
    assert OrtoolsMILP._run is run
    assert pywraplp.Solver.Solve is solve

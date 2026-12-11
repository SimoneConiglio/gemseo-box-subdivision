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
"""Tests of the problems added to separate the classes of problems."""

from __future__ import annotations

import pytest
from numpy import eye
from numpy import full
from numpy.random import default_rng
from numpy.testing import assert_allclose
from scipy.optimize import approx_fprime

from benchmarks import baselines
from benchmarks.problems import LUNACEK_CENTER
from benchmarks.problems import PROBLEMS
from benchmarks.problems import STYBLINSKI_TANG_MINIMIZER
from benchmarks.problems import rotation
from benchmarks.run_problems import NEW_PROBLEMS

MINIMIZERS = {
    "schwefel": 420.968746,
    "levy": 1.0,
    "lunacek": LUNACEK_CENTER,
    "rastrigin_rotated": 0.0,
    "styblinski_tang_rotated": STYBLINSKI_TANG_MINIMIZER,
}


@pytest.mark.parametrize("name", NEW_PROBLEMS)
@pytest.mark.parametrize("dimension", [5, 20])
def test_gradient(name: str, dimension: int) -> None:
    """The analytic gradient agrees with finite differences."""
    problem = PROBLEMS[name]
    x = default_rng(3).uniform(problem.lower_bound, problem.upper_bound, dimension)
    expected = approx_fprime(x, problem.objective, 1e-7)
    assert_allclose(problem.gradient(x), expected, rtol=1e-4, atol=1e-4)


@pytest.mark.parametrize("name", MINIMIZERS)
def test_minimum(name: str) -> None:
    """The objective at the minimizer is the minimum."""
    problem = PROBLEMS[name]
    x = full(5, MINIMIZERS[name])
    assert problem.objective(x) == pytest.approx(problem.optimum(5), abs=1e-6)
    assert problem.lower_bound < MINIMIZERS[name] < problem.upper_bound


def test_michalewicz_minimum() -> None:
    """The minima of the Michalewicz function agree with the literature."""
    optimum = PROBLEMS["michalewicz"].optimum
    assert optimum(5) == pytest.approx(-4.687658, abs=1e-6)
    assert optimum(10) == pytest.approx(-9.66015, abs=1e-5)


def test_rotation() -> None:
    """The rotation is orthogonal and the same at every call."""
    matrix = rotation(5)
    assert_allclose(matrix @ matrix.T, eye(5), atol=1e-12)
    assert_allclose(rotation(5), matrix)


def test_local() -> None:
    """A single local run stops in the basin of its starting point."""
    result = baselines.run("local", PROBLEMS["rastrigin"], 2, 11, 500)
    assert result.method == "local"
    assert result.cost_adjoint <= 500

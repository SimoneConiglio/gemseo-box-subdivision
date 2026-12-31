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
"""Tests for the coefficients of the cuts fitted to the boxes solved."""

from __future__ import annotations

import pytest
from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import array
from numpy import eye
from numpy import inf
from numpy import ones
from numpy import unique
from numpy import zeros
from numpy.random import default_rng
from numpy.testing import assert_allclose

from gemseo_box_subdivision import _secant_fix
from gemseo_box_subdivision._fitted_coefficients import fit

SIZES = [5, 3, 4]


def _designs(n_boxes: int, seed: int = 1):  # noqa: ANN202
    """Return random one-hot designs and their intervals."""
    rng = default_rng(seed)
    intervals = array([rng.integers(0, size, n_boxes) for size in SIZES]).T
    blocks = [eye(size)[intervals[:, j]] for j, size in enumerate(SIZES)]
    return array([[*a, *b, *c] for a, b, c in zip(*blocks, strict=True)]), intervals


def _master() -> OuterApproximationOptimizer:
    """Return a master that knows its catalogues only."""

    class Space:
        variable_names = ("x", "y", "z")

    master = OuterApproximationOptimizer.__new__(OuterApproximationOptimizer)
    master.design_space = Space()
    master.n_members = dict.fromkeys("xyz", 1)
    master.n_catalogues = dict(zip("xyz", SIZES, strict=True))
    return master


def test_additive_function_recovered() -> None:
    """The fit predicts a sum of functions of one variable at boxes not solved."""
    designs, intervals = _designs(40)
    values = ((intervals - array([3, 1, 2])) ** 2).sum(axis=1).astype(float)
    others, other_intervals = _designs(30, seed=2)
    expected = ((other_intervals - array([3, 1, 2])) ** 2).sum(axis=1)
    coefficients = fit(designs, values, SIZES, 0.0)
    predictions = values.mean() + (others - designs.mean(axis=0)) @ coefficients
    # The highest values are capped, so that they are compared below the cap only.
    low = expected < 8  # noqa: PLR2004
    assert abs(predictions - expected)[low].max() < 1.0


def test_scale() -> None:
    """The coefficients follow the units of the objective: nothing to tune."""
    designs, _ = _designs(15)
    values = default_rng(3).normal(size=15)
    reference = fit(designs, values, SIZES, 1.0)
    assert_allclose(fit(designs, 1e4 * values + 7.0, SIZES, 1.0), 1e4 * reference)


def test_deviation_lowers_the_coefficients() -> None:
    """The standard deviation lowers every coefficient, most where unexplored."""
    designs, _ = _designs(15)
    designs[:, 0] = 0.0
    values = default_rng(3).normal(size=15)
    lowered = fit(designs, values, SIZES, 0.0) - fit(designs, values, SIZES, 1.0)
    assert (lowered >= 0.0).all()
    assert lowered.max() > 0.0


@pytest.mark.parametrize("values", [array([1.0]), ones(4)])
def test_nothing_to_fit(values) -> None:  # noqa: ANN001
    """One box, or equal values, give null coefficients."""
    designs, _ = _designs(len(values))
    assert_allclose(fit(designs, values, SIZES, 1.0), zeros(sum(SIZES)))


@pytest.mark.parametrize("n_outputs", [1, 2])
def test_highest_cut(n_outputs: int) -> None:
    """The cut kept is the maximum of the cuts through every box."""
    designs, _ = _designs(12)
    values = default_rng(3).normal(size=(12, n_outputs))
    slopes, alphas, tops = _secant_fix._highest_cut(
        _master(), list(designs), list(values), (n_outputs, sum(SIZES)), 0.0
    )
    others, _ = _designs(6, seed=5)
    for j in range(n_outputs):
        coefficients = fit(designs, values[:, j], SIZES, 0.0)
        assert_allclose(slopes[0][j], coefficients)
        expected = [(values[:, j] + (o - designs) @ coefficients).max() for o in others]
        assert_allclose(tops[0][j] + (others - alphas[0]) @ coefficients, expected)


def _solve(master, designs, radius: float = 1.0, **histories):  # noqa: ANN001, ANN003, ANN202
    """Solve the master after some boxes."""
    n_boxes = len(designs)
    return _secant_fix._solve_milp(
        master,
        [zeros((1, 12))] * n_boxes,
        list(designs),
        list(default_rng(3).normal(size=n_boxes)),
        histories.get("ineq", []),
        [zeros(1)] * len(histories.get("ineq", [])),
        [zeros((1, 12))] * len(histories.get("ineq", [])),
        histories.get("eq", []),
        [],
        [],
        [],
        [],
        [],
        [],
        designs[0],
        current_step=radius,
    )


def test_radius_and_exclusions(monkeypatch) -> None:
    """The radius doubles until a box is new; the farther boxes are not excluded."""
    master = _master()
    master.n_parallel_points = 4
    master._max_feasible_history_size = master._max_infeasible_history_size = 100
    setattr(master, _secant_fix._WEIGHTS, lambda alpha: alpha)
    designs, intervals = _designs(9)
    distances = (unique(intervals, axis=0) != intervals[0]).sum(axis=1)
    calls = []

    def solve(self, *args, current_step: float) -> tuple:  # noqa: ANN001, ANN002
        assert len(args[0]) == len(args[1]) == len(args[2]) == 1
        calls.append((current_step, len(args[9])))
        return zeros(12), 0.0, current_step > 1

    known = iter([True, False])
    master._is_previously_computed = lambda _: next(known)
    monkeypatch.setattr(_secant_fix, "_original_solve", solve)
    with _secant_fix.correction(_secant_fix.FITTED):
        _solve(master, designs)
    assert calls == [(r, (distances <= r).sum()) for r in (1, 2, 3)]
    assert master.feasible_history_size == 13  # noqa: PLR2004
    assert master.infeasible_history_size == 4  # noqa: PLR2004
    # The fitted cuts are no bound: the master does not stop on them.
    assert master.epsilon == inf


def test_constraints_of_the_master() -> None:
    """The histories of several constraints, not told apart, are refused."""
    designs, _ = _designs(3)
    with _secant_fix.correction(_secant_fix.FITTED):
        with pytest.raises(NotImplementedError, match="one inequality"):
            _solve(_master(), designs, ineq=[designs[0], designs[0]])
        with pytest.raises(NotImplementedError, match="no equality"):
            _solve(_master(), designs, eq=[designs[0]])


def test_method_restored() -> None:
    """The master is left as it was once the run is over."""
    solve = OuterApproximationOptimizer._solve_milp
    with _secant_fix.installed():
        assert OuterApproximationOptimizer._solve_milp is not solve
    assert OuterApproximationOptimizer._solve_milp is solve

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
"""The triangular design of the probes, as the sweep driver applies it."""

from __future__ import annotations

from dataclasses import dataclass

import pytest
from gemseo_bilevel_outer_approximation.algos.opt.core import (
    outer_approximation_optimizer as core,
)
from numpy import geomspace
from numpy import zeros
from numpy.testing import assert_array_equal

from gemseo_box_subdivision import SweptBoxSubdivisionSettings
from gemseo_box_subdivision import settings as settings_module
from gemseo_box_subdivision._convexity_sweep_driver import _CURRENT_STEP
from gemseo_box_subdivision._convexity_sweep_driver import _triangular_radius
from gemseo_box_subdivision._convexity_sweep_driver import _with_step
from gemseo_box_subdivision._convexity_sweep_driver import distinct_integer_radii
from gemseo_box_subdivision._convexity_sweep_driver import drive_the_sweep


@dataclass
class _Master:
    """The part of the master the triangular design reads."""

    n_parallel_points: int = 6
    current_step: float = 8.0
    min_step: float = 1.0
    min_dfk: float = 0.0

    def _is_previously_computed(self, alpha) -> bool:  # noqa: ANN001
        return False


def test_with_step_positional() -> None:
    """The radius replaces the positional argument of the master."""
    args = tuple(range(_CURRENT_STEP + 1))
    new_args, kwargs = _with_step(args, {}, 3.0)
    assert new_args[_CURRENT_STEP] == pytest.approx(3.0)
    assert new_args[:_CURRENT_STEP] == args[:_CURRENT_STEP]
    assert kwargs == {}


def test_with_step_keyword() -> None:
    """A radius passed by keyword, or not passed, is set by keyword."""
    assert _with_step((1, 2), {"current_step": 1.0}, 3.0) == (
        (1, 2),
        {"current_step": 3.0},
    )
    assert _with_step((1, 2), {}, 3.0) == ((1, 2), {"current_step": 3.0})


@pytest.mark.parametrize(
    ("lowest", "highest", "levels", "expected"),
    [
        (1.0, 4.0, 3, [1, 2, 4]),
        (2.0, 8.0, 4, [2, 3, 5, 8]),
        (1.0, 3.0, 3, [1, 2, 3]),
        (1.0, 3.5, 3, [1, 2, 3]),
        (0.1 * 10, 0.1 * 30, 3, [1, 2, 3]),
    ],
)
def test_distinct_integer_radii(lowest, highest, levels, expected) -> None:  # noqa: ANN001
    """The radii are distinct integers within the interval."""
    assert_array_equal(distinct_integer_radii(lowest, highest, levels), expected)


def test_too_few_integers() -> None:
    """Without enough integers, the geometric spread is kept."""
    assert_array_equal(distinct_integer_radii(1.0, 2.0, 3), geomspace(1.0, 2.0, num=3))


def test_triangular_radius() -> None:
    """The radii span the ratio asked for, from the floor of the master."""
    settings = SweptBoxSubdivisionSettings(
        n_parallel_points=6, probe_design="triangular", radius_span=8.0
    )
    radii = [_triangular_radius(_Master(), settings, i, 3) for i in range(3)]
    assert radii == [1.0, 3.0, 8.0]
    assert _triangular_radius(
        _Master(current_step=1.0), settings, 0, 3
    ) == pytest.approx(1.0)
    assert _triangular_radius(_Master(), settings, 0, 1) == pytest.approx(8.0)


def test_the_driver_gives_each_probe_its_radius_and_rung() -> None:
    """Each of the six probes solves a distinct pair of a radius and a rung."""
    solved = []

    def _solve(self, *args, **kwargs):  # noqa: ANN001, ANN002, ANN003, ANN202
        solved.append((args[_CURRENT_STEP], self.min_dfk))
        return zeros((1, 1)), None, True

    settings = SweptBoxSubdivisionSettings(
        n_parallel_points=6, probe_design="triangular", radius_span=8.0, max_value=1.0
    )
    original = core.OuterApproximationOptimizer._solve_milp
    core.OuterApproximationOptimizer._solve_milp = _solve
    try:
        with drive_the_sweep(settings):
            patched = core.OuterApproximationOptimizer._solve_milp
            master = _Master()
            for radius in geomspace(4.0, 8.0, 6):
                patched(master, None, None, (3.0, 11.0), *[None] * 11, float(radius))
    finally:
        core.OuterApproximationOptimizer._solve_milp = original

    assert [step for step, _ in solved] == [1.0, 3.0, 3.0, 8.0, 8.0, 8.0]
    assert len(set(solved)) == 6
    rungs = sorted({rung for _, rung in solved})
    assert len(rungs) == 3
    assert [rung for _, rung in solved] == [
        rungs[0],
        rungs[0],
        rungs[1],
        rungs[0],
        rungs[1],
        rungs[2],
    ]


@pytest.mark.parametrize(
    "setting",
    [{"probe_design": "triangular"}, {"radius_span": 4.0}, {"headroom": 2.0}],
)
def test_refused_where_the_master_sweeps(monkeypatch, setting) -> None:  # noqa: ANN001
    """The settings of the driver are refused where the master sweeps itself."""
    monkeypatch.setattr(settings_module, "MASTER_SWEEPS_CONVEXITY", True)
    with pytest.raises(ValueError, match="sweeps it itself"):
        SweptBoxSubdivisionSettings(n_parallel_points=6, **setting)

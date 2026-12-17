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
"""Tests of the studies of the second round of review."""

from __future__ import annotations

import gemseo
import pytest
from gemseo.algos.design_space import DesignSpace
from numpy import array
from numpy.testing import assert_allclose

from benchmarks.baselines import initial_design_seeded as _initial_design_seeded
from benchmarks.problems import PROBLEMS
from benchmarks.problems import RASTRIGIN_SCALES


@pytest.mark.parametrize(("label", "scale"), RASTRIGIN_SCALES.items())
def test_scaled_rastrigin(label: str, scale: float) -> None:
    """The scaled functions are the Rastrigin function times their factor."""
    x = array([0.3, -1.2, 2.5])
    scaled = PROBLEMS[f"rastrigin_{label}"]
    original = PROBLEMS["rastrigin"]
    assert scaled.objective(x) == pytest.approx(scale * original.objective(x))
    assert_allclose(scaled.gradient(x), scale * original.gradient(x))
    assert scaled.optimum(3) == pytest.approx(0.0)


def _design() -> list[list[int]]:
    """Return an optimized Latin hypercube over five integer components."""
    space = DesignSpace()
    space.add_variable(
        "a", size=5, lower_bound=0, upper_bound=9, type_="integer", value=0
    )
    return gemseo.compute_doe(
        variables_space=space, algo_name="OT_OPT_LHS", n_samples=4
    ).tolist()


def test_initial_design_seeded() -> None:
    """The seed of the starting point changes the design, and is then removed."""
    default = _design()
    with _initial_design_seeded(2):
        seeded = _design()
    assert seeded != default
    assert _design() == default

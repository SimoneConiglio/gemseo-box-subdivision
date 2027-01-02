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
from numpy import array
from numpy import eye
from numpy import ones
from numpy import zeros
from numpy.random import default_rng
from numpy.testing import assert_allclose

from gemseo_box_subdivision._fitted_coefficients import fit

SIZES = [5, 3, 4]


def _designs(n_boxes: int, seed: int = 1):  # noqa: ANN202
    """Return random one-hot designs and their intervals."""
    rng = default_rng(seed)
    intervals = array([rng.integers(0, size, n_boxes) for size in SIZES]).T
    blocks = [eye(size)[intervals[:, j]] for j, size in enumerate(SIZES)]
    return array([[*a, *b, *c] for a, b, c in zip(*blocks, strict=True)]), intervals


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

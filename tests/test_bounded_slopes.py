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
"""Tests of the extrapolation of the slopes bounded to the adjacent intervals."""

from __future__ import annotations

import pytest
from gemseo_bilevel_outer_approximation.algos.opt.core.outer_approximation_optimizer import (  # noqa: E501
    OuterApproximationOptimizer,
)
from numpy import array
from numpy.testing import assert_array_equal

from gemseo_box_subdivision import _bounded_slopes
from gemseo_box_subdivision._bounded_slopes import bounded
from gemseo_box_subdivision._bounded_slopes import extrapolation


def test_slopes_beyond_the_adjacent_intervals_are_those_of_the_adjacent_ones():
    """The slope is constant beyond the adjacent intervals, on each side."""
    slope = array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 10.0, 20.0, 30.0])
    alpha = array([0, 0, 1, 0, 0, 0, 0, 0, 1.0])
    assert_array_equal(
        bounded(slope, alpha, [6, 3]),
        [2.0, 2.0, 3.0, 4.0, 4.0, 4.0, 20.0, 20.0, 30.0],
    )


def test_two_intervals_per_variable_are_left_unchanged():
    """With two intervals, every interval is adjacent."""
    slope = array([[1.0, -2.0, 3.0, 5.0]])
    alpha = array([1.0, 0, 0, 1.0])
    bounded_slope = bounded(slope, alpha, [2, 2])
    assert bounded_slope.shape == slope.shape
    assert_array_equal(bounded_slope, slope)


def test_the_cut_is_unchanged_at_the_adjacent_boxes():
    """The first-order prediction at a box changing an adjacent interval holds."""
    slope = array([0.5, -1.0, 2.0, 7.0, -3.0])
    alpha = array([0, 1.0, 0, 0, 0])
    neighbour = array([0, 0, 1.0, 0, 0])
    far = array([0, 0, 0, 0, 1.0])
    corrected = bounded(slope, alpha, [5])
    assert corrected @ (neighbour - alpha) == slope @ (neighbour - alpha)
    assert corrected @ (far - alpha) == corrected @ (neighbour - alpha)


def test_an_unknown_mode_is_refused():
    """Only the modes of the module are accepted."""
    with pytest.raises(ValueError, match="slope extrapolation"), extrapolation("x"):
        pass


def test_the_solve_of_the_master_is_restored():
    """The solve of the master is the original one outside the context."""
    method = OuterApproximationOptimizer._solve_milp
    with extrapolation("adjacent"):
        assert OuterApproximationOptimizer._solve_milp is not method
        assert _bounded_slopes._mode == "adjacent"
    assert OuterApproximationOptimizer._solve_milp is method
    assert _bounded_slopes._mode == "linear"

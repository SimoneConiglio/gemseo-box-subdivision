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
"""Tests of the initial design kept where no other box is found."""

from __future__ import annotations

from types import SimpleNamespace

from numpy import array
from numpy.testing import assert_array_equal

from gemseo_box_subdivision import _initial_design_fallback as fallback


def test_build_doe_keeps_distinct_boxes(monkeypatch) -> None:
    """Check that a box without solution is dropped rather than failing."""

    def original(self, n, algorithm, x0):  # noqa: ANN001, ANN202
        boxes = [x0, array([0, 1])]
        while len(boxes) < n:
            boxes.append(self._solve_milp(boxes, x0)[0])
        return array(boxes)

    monkeypatch.setattr(fallback, "_original", original)
    master = SimpleNamespace(_solve_milp=lambda *_: None)
    design = fallback.build_doe(master, 4, "lhs", array([1, 0]))
    assert_array_equal(design, array([[1, 0], [0, 1]]))
    assert master._solve_milp(None) is None


def test_build_doe_unchanged_with_solutions(monkeypatch) -> None:
    """Check that a design whose problems all have a solution is unchanged."""
    solutions = iter([array([1, 1]), array([0, 0])])

    def original(self, n, algorithm, x0):  # noqa: ANN001, ANN202
        boxes = [x0]
        while len(boxes) < n:
            boxes.append(self._solve_milp(boxes, x0)[0])
        return array(boxes)

    monkeypatch.setattr(fallback, "_original", original)
    master = SimpleNamespace(_solve_milp=lambda *_: (next(solutions), 0.0, True))
    design = fallback.build_doe(master, 3, "lhs", array([1, 0]))
    assert_array_equal(design, array([[1, 0], [1, 1], [0, 0]]))

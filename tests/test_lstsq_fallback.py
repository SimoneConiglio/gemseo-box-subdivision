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
"""Tests for the fallback of the least squares of the master."""

from __future__ import annotations

from gemseo_bilevel_outer_approximation.algos.opt.core import (
    outer_approximation_optimizer as core,
)
from numpy import array
from numpy.linalg import LinAlgError
from numpy.testing import assert_allclose

from gemseo_box_subdivision import _lstsq_fallback


def test_installed() -> None:
    """The master solves its least squares with the fallback in the context."""
    original = core.lstsq
    assert original is not _lstsq_fallback.lstsq
    with _lstsq_fallback.installed():
        assert core.lstsq is _lstsq_fallback.lstsq
    assert core.lstsq is original


def test_unchanged_where_numpy_succeeds() -> None:
    """A solve NumPy makes is returned as it is."""
    a = array([[2.0, 1.0], [1.0, 2.0]])
    assert_allclose(_lstsq_fallback.lstsq(a, array([1.0, 0.0]))[0], [2 / 3, -1 / 3])


def test_gelss_where_numpy_fails(monkeypatch) -> None:  # noqa: ANN001
    """The minimum-norm solution is computed with gelss where gelsd fails."""

    def fail(*args, **kwargs):  # noqa: ANN002, ANN003, ANN202, ARG001
        raise LinAlgError

    monkeypatch.setattr(_lstsq_fallback, "_numpy_lstsq", fail)
    a = array([[1.0, 1.0], [1.0, 1.0]])
    solution, _, rank, _ = _lstsq_fallback.lstsq(a, array([2.0, 2.0]))
    assert rank == 1
    assert_allclose(solution, [1.0, 1.0])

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
"""Tests for the reading of a HiGHS solve stopped at its node limit."""

from __future__ import annotations

from types import SimpleNamespace

from gemseo.algos.opt.scipy_milp import scipy_milp as gemseo_milp
from numpy import array

from gemseo_box_subdivision import _highs_limit


def _returning(result):  # noqa: ANN001, ANN202
    return lambda *args, **kwargs: result  # noqa: ARG005


def test_installed() -> None:
    """The MILP of GEMSEO goes through the mapping."""
    assert gemseo_milp.milp is _highs_limit.milp


def test_node_limit_is_a_limit(monkeypatch) -> None:  # noqa: ANN001
    """A stop at the node limit with a solution has the status 1."""
    result = SimpleNamespace(
        status=4,
        x=array([1.0]),
        success=False,
        message="The HiGHS status code was not recognized. (HiGHS Status 16: x)",
    )
    monkeypatch.setattr(_highs_limit, "_milp", _returning(result))
    assert _highs_limit.milp().status == 1


def test_other_failures_unchanged(monkeypatch) -> None:  # noqa: ANN001
    """A status 4 without a solution, or for another reason, is kept."""
    for x, message in ((None, "HiGHS Status 16"), (array([1.0]), "HiGHS Status 4")):
        result = SimpleNamespace(status=4, x=x, success=False, message=message)
        monkeypatch.setattr(_highs_limit, "_milp", _returning(result))
        assert _highs_limit.milp().status == 4

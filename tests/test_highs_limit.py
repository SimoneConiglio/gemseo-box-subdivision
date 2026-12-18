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
    """The MILP of GEMSEO goes through the mapping within the context only."""
    original = gemseo_milp.milp
    assert original is not _highs_limit.milp
    with _highs_limit.installed():
        with _highs_limit.installed():
            assert gemseo_milp.milp is _highs_limit.milp
        assert gemseo_milp.milp is _highs_limit.milp
    assert gemseo_milp.milp is original


def test_master_fixes_scoped() -> None:
    """Both fixes are applied together, and removed together."""
    from gemseo_bilevel_outer_approximation.algos.opt.core import (  # noqa: PLC0415
        outer_approximation_optimizer as core,
    )

    from gemseo_box_subdivision import _lstsq_fallback  # noqa: PLC0415
    from gemseo_box_subdivision._master_fixes import master_fixes  # noqa: PLC0415

    with master_fixes():
        assert gemseo_milp.milp is _highs_limit.milp
        assert core.lstsq is _lstsq_fallback.lstsq
    assert gemseo_milp.milp is not _highs_limit.milp
    assert core.lstsq is not _lstsq_fallback.lstsq


def test_node_limit_is_a_limit(monkeypatch) -> None:  # noqa: ANN001
    """A stop at the node limit with a solution has the status 1."""
    result = SimpleNamespace(
        status=4,
        x=array([1.0]),
        success=False,
        message="The HiGHS status code was not recognized. (HiGHS status  16: x)",
    )
    monkeypatch.setattr(_highs_limit, "_milp", _returning(result))
    assert _highs_limit.milp().status == 1


def test_other_failures_unchanged(monkeypatch) -> None:  # noqa: ANN001
    """A status 4 without a solution, or for another reason, is kept."""
    for x, message in (
        (None, "HiGHS Status 16"),
        (array([1.0]), "HiGHS Status 4"),
        (array([1.0]), "HiGHS Status 160"),
    ):
        result = SimpleNamespace(status=4, x=x, success=False, message=message)
        monkeypatch.setattr(_highs_limit, "_milp", _returning(result))
        assert _highs_limit.milp().status == 4


def test_negligible_coefficients_dropped() -> None:
    """Coefficients below the tolerance times their row maximum become zero."""
    from scipy.optimize import LinearConstraint  # noqa: PLC0415

    constraint = _highs_limit.drop_negligible(
        LinearConstraint(array([[2.0, 1e-9, 1e-3], [1e-12, 1.0, 0.0]]), -1.0, 1.0)
    )
    assert (array([[2.0, 0.0, 1e-3], [0.0, 1.0, 0.0]]) == constraint.A).all()


def test_negligible_coefficients_dropped_sparse() -> None:
    """A sparse matrix stays sparse, with the same coefficients dropped."""
    from scipy.optimize import LinearConstraint  # noqa: PLC0415
    from scipy.sparse import csr_array  # noqa: PLC0415
    from scipy.sparse import issparse  # noqa: PLC0415

    matrix = csr_array(array([[2.0, 1e-9, 1e-3], [1e-12, 1.0, 0.0], [0, 0, 0]]))
    constraint = _highs_limit.drop_negligible(LinearConstraint(matrix, -1.0, 1.0))
    assert issparse(constraint.A)
    assert constraint.A.nnz == 3
    assert (
        array([[2.0, 0.0, 1e-3], [0.0, 1.0, 0.0], [0, 0, 0]]) == constraint.A.toarray()
    ).all()
    assert matrix.nnz == 5


def test_time_limit_passed(monkeypatch) -> None:  # noqa: ANN001
    """The time limit of the master reaches SciPy under its own name."""
    seen = {}

    def solve(*args, **kwargs):  # noqa: ANN002, ANN003, ANN202, ARG001
        seen.update(kwargs["options"])
        return SimpleNamespace(status=0, x=array([1.0]), message="")

    monkeypatch.setattr(_highs_limit, "_milp", solve)
    _highs_limit.milp(options={"milp_time_limit": 10, "node_limit": 5})
    assert seen == {"time_limit": 10.0, "node_limit": 5}


def test_time_limit_warned(monkeypatch, caplog) -> None:  # noqa: ANN001
    """A solve stopped at its time limit is reported, its result unchanged."""
    for x, word in ((array([1.0]), "with"), (None, "without")):
        result = SimpleNamespace(status=1, x=x, message="HiGHS Status 13: ...")
        monkeypatch.setattr(_highs_limit, "_milp", _returning(result))
        caplog.clear()
        with caplog.at_level("WARNING", logger=_highs_limit.__name__):
            assert _highs_limit.milp(options={"milp_time_limit": 600}) is result
        assert f"time limit of 600 s, {word} a solution" in caplog.text
        assert result.status == 1


def test_no_time_limit_no_warning(monkeypatch, caplog) -> None:  # noqa: ANN001
    """Without a time limit, nothing is reported."""
    result = SimpleNamespace(status=1, x=None, message="HiGHS Status 13: ...")
    monkeypatch.setattr(_highs_limit, "_milp", _returning(result))
    with caplog.at_level("WARNING", logger=_highs_limit.__name__):
        _highs_limit.milp(options={})
    assert not caplog.text

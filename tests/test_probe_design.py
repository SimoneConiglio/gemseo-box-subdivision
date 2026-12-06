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
"""Tests for the triangular design of the probes of the sweep."""

from __future__ import annotations

import pytest

from gemseo_box_subdivision.settings import SweptBoxSubdivisionSettings
from gemseo_box_subdivision.settings import triangular_assignment
from gemseo_box_subdivision.settings import triangular_levels


@pytest.mark.parametrize(
    ("n_probes", "levels"), [(1, 1), (3, 2), (6, 3), (10, 4), (4, None), (8, None)]
)
def test_levels(n_probes, levels) -> None:  # noqa: ANN001
    """A triangular number of probes gives the number of radii."""
    assert triangular_levels(n_probes) == levels


def test_assignment() -> None:
    """Radius i is probed at rungs 0 to i, the widest at the top rung last."""
    assert [triangular_assignment(6, probe) for probe in range(6)] == [
        (0, 0, 3),
        (1, 0, 3),
        (1, 1, 3),
        (2, 0, 3),
        (2, 1, 3),
        (2, 2, 3),
    ]


def test_assignment_out_of_range() -> None:
    """A probe past the last is the last, the conservative end."""
    assert triangular_assignment(6, 9) == (2, 2, 3)


def test_not_triangular() -> None:
    """The triangular design refuses a number of probes that is not triangular."""
    with pytest.raises(ValueError, match="triangular number"):
        SweptBoxSubdivisionSettings(n_parallel_points=8, probe_design="triangular")


def test_unknown_design() -> None:
    """An unknown design is refused."""
    with pytest.raises(ValueError, match="probe design"):
        SweptBoxSubdivisionSettings(probe_design="square")


def test_headroom() -> None:
    """The headroom lifts the observed spread to the top of the ladder."""
    settings = SweptBoxSubdivisionSettings(n_parallel_points=4, headroom=1.0)
    assert settings.create_sweep(5.0).max_value == pytest.approx(5.0)


def test_master_time_limit() -> None:
    """The time limit is passed to the master, and only when it is set."""
    assert "time_limit_milliseconds" not in (
        SweptBoxSubdivisionSettings().to_master_settings()
    )
    settings = SweptBoxSubdivisionSettings(master_time_limit=2000)
    assert settings.to_master_settings()["time_limit_milliseconds"] == 2000


def test_highs_node_limit() -> None:
    """HiGHS and its node limit are passed to the master."""
    settings = SweptBoxSubdivisionSettings(
        master_milp_solver="highs", master_node_limit=1000
    ).to_master_settings()
    assert settings["scipy"] is True
    assert settings["node_limit"] == 1000


def test_node_limit_needs_highs() -> None:
    """CBC takes no node limit."""
    with pytest.raises(ValueError, match="only HiGHS"):
        SweptBoxSubdivisionSettings(master_node_limit=1000)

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
"""The settings of the mixed-integer solves of the master."""

from __future__ import annotations

import pytest

from gemseo_box_subdivision.settings import SweptBoxSubdivisionSettings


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

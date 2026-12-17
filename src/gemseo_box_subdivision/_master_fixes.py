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
"""The corrections applied to the master while a run solves it.

They patch functions of SciPy and of the master that every user of those
packages shares, so they are applied only for the duration of a run, by
:func:`master_fixes`, never at import. A script driving the master without
:class:`.BoxSubdivisionScenario` enters the context itself, or calls
:func:`install` once for the life of the process.
"""

from __future__ import annotations

from contextlib import ExitStack
from contextlib import contextmanager
from typing import TYPE_CHECKING

from gemseo_box_subdivision import _highs_limit
from gemseo_box_subdivision import _initial_design_fallback
from gemseo_box_subdivision import _lstsq_fallback
from gemseo_box_subdivision import _ortools_master
from gemseo_box_subdivision import _secant_fix

if TYPE_CHECKING:
    from collections.abc import Iterator

_process_wide = ExitStack()
"""The contexts entered by :func:`install`."""


@contextmanager
def master_fixes() -> Iterator[None]:
    """Apply the corrections of the master within the context.

    Yields:
        Nothing.
    """
    with (
        _highs_limit.installed(),
        _lstsq_fallback.installed(),
        _initial_design_fallback.installed(),
        _ortools_master.installed(),
        _secant_fix.installed(),
    ):
        yield


def install() -> None:
    """Apply the corrections of the master until the process ends."""
    _process_wide.enter_context(master_fixes())

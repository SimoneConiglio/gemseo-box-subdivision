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
"""Select a preset of the GGP package for ``sc2d_box_subdivision``.

Some versions of ``benchmarks/sc2d_box_subdivision.py`` of the GGP package
define ``select_preset``; the others read the preset from their module
attribute ``PRESET``, which is then pointed at ``ggp/cli/presets/<name>.yaml``.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from types import ModuleType


def select_preset(sc2d: ModuleType, name: str) -> None:
    """Make ``sc2d_box_subdivision`` load a preset of the GGP package.

    Args:
        sc2d: The module ``sc2d_box_subdivision``.
        name: The name of the preset.

    Raises:
        FileNotFoundError: When the GGP package has no such preset.
    """
    if hasattr(sc2d, "select_preset"):
        sc2d.select_preset(name)
        return

    path = Path(sc2d.__file__).resolve().parents[1] / "ggp" / "cli" / "presets"
    path /= f"{name}.yaml"
    if not path.is_file():
        msg = f"The GGP package has no preset {name}: {path} does not exist."
        raise FileNotFoundError(msg)

    sc2d.PRESET = path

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
"""The style shared by the figures of the paper.

The figures are written by the PGF backend at their final size, with the fonts
of the manuscript. The colours are those of its TikZ figures, ``figblue`` and
``figred``, and a method keeps its colour in every figure.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import matplotlib as mpl

if TYPE_CHECKING:
    from pathlib import Path

mpl.use("pgf")

BLUE, RED = "#257de0", "#bf0000"
"""The colours of the surrogate master and of the outer approximation."""

GREEN, YELLOW, GRAY = "#1baf7a", "#eda100", "0.6"
"""The colours of multistart, of tunneling and of the random boxes."""

WIDTH = 6.3
"""The width of the text of the manuscript, in inches."""

SEQUENTIAL = mpl.colors.LinearSegmentedColormap.from_list(
    "figblues", ["#0b2f5c", BLUE, "#e6f0fc"]
)
"""The colours of a value, the lowest being the darkest."""

mpl.rcParams.update({
    "pgf.texsystem": "pdflatex",
    "pgf.rcfonts": False,
    "pgf.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern}\usepackage{amsmath}",
    "font.family": "serif",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "lines.linewidth": 1.4,
})


def save(figure, path: Path) -> None:  # noqa: ANN001
    """Write a figure at its final size.

    Args:
        figure: The figure.
        path: The PDF file.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=300)

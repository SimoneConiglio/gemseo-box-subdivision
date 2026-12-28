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
"""Draw the figure of the subdivision of the paper, ``subdivision.pdf``.

python -m benchmarks.subdivision_figure paper/figures/subdivision.pdf
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from benchmarks import figure_style as style


def draw(path: Path) -> None:
    """Draw the boxes of a design space and the growth of the master problem.

    Args:
        path: The PDF file.
    """
    import matplotlib.pyplot as plt  # noqa: PLC0415

    figure, (left, right) = plt.subplots(
        1, 2, figsize=(style.WIDTH, 2.6), layout="constrained", width_ratios=(1, 1.25)
    )
    x = np.linspace(-4.1, 5.9, 401)
    xx, yy = np.meshgrid(x, x)
    f = 20 + xx**2 + yy**2 - 10 * (np.cos(2 * np.pi * xx) + np.cos(2 * np.pi * yy))
    left.imshow(
        f,
        origin="lower",
        extent=(-4.1, 5.9, -4.1, 5.9),
        cmap="Greys_r",
        vmin=-25,
        interpolation="bilinear",
    )
    ticks = np.linspace(-4.1, 5.9, 11)
    for t in ticks:
        left.axvline(t, color="black", lw=0.4)
        left.axhline(t, color="black", lw=0.4)
    left.add_patch(
        plt.Rectangle(
            (ticks[4], ticks[4]), 1, 1, fill=False, ec=style.BLUE, lw=2, zorder=5
        )
    )
    left.plot(0, 0, "*", color=style.RED, ms=8, mec="white", mew=0.5, zorder=6)
    left.set(xlabel="$x_1$", ylabel="$x_2$")
    left.set(xticks=range(-4, 6, 2), yticks=range(-4, 6, 2))

    n = np.arange(1, 11)
    for m, color in ((10, style.BLUE), (2, style.RED)):
        right.semilogy(n, float(m) ** n, color=color, label=f"boxes, $m_j = {m}$")
        label = f"binary variables, $m_j = {m}$"
        right.semilogy(n, m * n, color=color, ls="--", label=label)
    right.set(xlabel="number of design variables $n$", ylabel="number", xlim=(1, 10))
    right.spines[["top", "right"]].set_visible(False)
    right.legend(loc="upper left")
    style.save(figure, path)


if __name__ == "__main__":
    draw(Path(sys.argv[1]))

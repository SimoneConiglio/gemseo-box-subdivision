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
"""Trusses of minimum mass whose bars choose a material and a profile in a catalogue.

The catalogue variables are the choices, one per bar; the continuous ones are the areas. The
constraints are the stress in tension and in compression, the buckling of each bar (Euler, with
a second moment of area c a^2 set by the profile), and a displacement. A profile of large c is
thin-walled: it resists buckling better, but its allowable compression is lower.
"""

from __future__ import annotations

import numpy as np

MATERIALS = {
    # Young's modulus (Pa), density (kg/m3), allowable stress (Pa)
    "aluminium": (72e9, 2800.0, 300e6),
    "titanium": (114e9, 4430.0, 700e6),
    "steel": (205e9, 7850.0, 600e6),
    "glass-epoxy": (40e9, 1900.0, 400e6),
}
PROFILES = {
    # c in I = c a^2, share of the allowable stress kept in compression
    "bar": (0.08, 1.0),
    "tube": (0.6, 0.8),
    "thin tube": (2.0, 0.45),
}
CATALOGUE = np.array([
    (e, rho, s, s * share, c)
    for e, rho, s in MATERIALS.values()
    for c, share in PROFILES.values()
])
"""One row per choice: modulus, density, allowable tension and compression, c."""
LOW, HIGH = 5e-5, 1e-2


class CatalogueTruss:
    """The mass and the constraints g <= 0 of a truss, with their derivatives."""

    def __init__(self, nodes, bars, fixed, loads, limit) -> None:  # noqa: ANN001, D107
        self.nodes, self.bars = np.asarray(nodes, float), np.asarray(bars)
        self.n, size = len(bars), self.nodes.size
        self.free = np.setdiff1d(np.arange(size), fixed)
        d = self.nodes[self.bars[:, 1]] - self.nodes[self.bars[:, 0]]
        self.length = np.linalg.norm(d, axis=1)
        b = np.zeros((self.n, size))
        for i, (p, q) in enumerate(self.bars):
            unit = d[i] / self.length[i]
            b[i, 2 * p : 2 * p + 2], b[i, 2 * q : 2 * q + 2] = -unit, unit
        self.b = b[:, self.free]
        f = np.zeros(size)
        for dof, value in loads:
            f[dof] = value
        self.f, self.limit = f[self.free], limit

    def areas(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the areas, exponential in the scaled variables, and their derivative."""
        rate = np.log(HIGH / LOW)
        a = LOW * np.exp(rate * u)
        return a, rate * a

    def __call__(self, z: np.ndarray, u: np.ndarray) -> tuple:
        """Return the mass, its gradient, the constraints and their Jacobian in u."""
        e, rho, tension, compression, c = CATALOGUE[z].T
        a, da = self.areas(u)
        s = e * a / self.length
        k = (self.b.T * s) @ self.b
        x = np.linalg.solve(k, self.f)
        strain = self.b @ x / self.length
        # Derivative of the strains with respect to each s_j.
        inverse = np.linalg.solve(k, self.b.T)
        ds = -(self.b @ inverse) * (strain * self.length) / self.length[:, None]
        ds *= e / self.length * da
        stress, dstress = e * strain, e[:, None] * ds
        euler = np.pi**2 * e * c / self.length**2  # Critical stress over the area.
        bend = -stress / (euler * a)
        dbend = -dstress / (euler * a)[:, None]
        dbend[np.diag_indices(self.n)] -= bend / a * da
        dx = -inverse * (strain * self.length) * (e / self.length * da)
        g = np.concatenate([
            stress / tension - 1,
            -stress / compression - 1,
            bend - 1,
            x / self.limit - 1,
            -x / self.limit - 1,
        ])
        jac = np.concatenate([
            dstress / tension[:, None],
            -dstress / compression[:, None],
            dbend,
            dx / self.limit,
            -dx / self.limit,
        ])
        w = rho * self.length
        return w @ a, w * da, g, jac


def cantilever(bays: int, height: float = 1.0, load: float = 1e5) -> CatalogueTruss:
    """Return a plane truss of ``bays`` bays of six bars, fewer the last vertical."""
    nodes = [(i, j) for i in range(bays + 1) for j in (0, height)]
    bars = []
    for i in range(bays):
        p = 2 * i
        bars += [(p, p + 2), (p + 1, p + 3), (p, p + 3), (p + 1, p + 2), (p + 2, p + 3)]
    return CatalogueTruss(
        nodes, bars, [0, 1, 2, 3], [(4 * bays + 1, -load)], 0.01 * bays
    )

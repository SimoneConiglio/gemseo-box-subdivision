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
"""Compliance of a composite plate with one fibre angle per patch.

Plane stress, bilinear rectangular elements, one unidirectional layer. The
derivative of the compliance is analytic.
"""

from __future__ import annotations

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

E1, E2, G12, NU12 = 181.0, 10.3, 7.17, 0.28
"""The moduli (GPa) and the Poisson ratio of a T300/5208 carbon-epoxy layer."""

POISSON = 1 - NU12**2 * E2 / E1
Q11, Q22, Q12, Q66 = E1 / POISSON, E2 / POISSON, NU12 * E2 / POISSON, G12
U = np.array([
    (3 * Q11 + 3 * Q22 + 2 * Q12 + 4 * Q66) / 8,
    (Q11 - Q22) / 2,
    (Q11 + Q22 - 2 * Q12 - 4 * Q66) / 8,
    (Q11 + Q22 + 6 * Q12 - 4 * Q66) / 8,
    (Q11 + Q22 - 2 * Q12 + 4 * Q66) / 8,
])
"""The invariants of the stiffness of the layer."""


def _basis() -> np.ndarray:
    """Return the matrices multiplying 1, cos 2t, sin 2t, cos 4t and sin 4t."""
    u1, u2, u3, u4, u5 = U
    return np.array([
        [[u1, u4, 0], [u4, u1, 0], [0, 0, u5]],
        [[u2, 0, 0], [0, -u2, 0], [0, 0, 0]],
        [[0, 0, u2 / 2], [0, 0, u2 / 2], [u2 / 2, u2 / 2, 0]],
        [[u3, -u3, 0], [-u3, u3, 0], [0, 0, -u3]],
        [[0, 0, u3], [0, 0, -u3], [u3, -u3, 0]],
    ])


class FiberPlate:
    """The compliance and its gradient with respect to the angles in radians."""

    def __init__(
        self, case: str, patches: tuple[int, int], elements: tuple[int, int] = (40, 20)
    ) -> None:
        """Assemble the matrices.

        Args:
        case: The supports and loads: ``tip``, ``mbb`` or ``two``.
        patches: The numbers of patches along the length and the height.
        elements: The numbers of elements along the length and the height.
        """
        nx, ny = elements
        px, py = patches
        self.n = px * py
        a, b = 2.0 / nx / 2, 1.0 / ny / 2
        gauss = 1 / np.sqrt(3)
        xi_n, eta_n = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])
        ke = np.zeros((5, 8, 8))
        for xi in (-gauss, gauss):
            for eta in (-gauss, gauss):
                dx = xi_n * (1 + eta * eta_n) / 4 / a
                dy = eta_n * (1 + xi * xi_n) / 4 / b
                strain = np.zeros((3, 8))
                strain[0, ::2], strain[1, 1::2] = dx, dy
                strain[2, ::2], strain[2, 1::2] = dy, dx
                ke += a * b * np.einsum("ji,kjl,lm->kim", strain, _basis(), strain)
        self.ke = ke
        ex, ey = (g.ravel() for g in np.meshgrid(range(nx), range(ny), indexing="ij"))
        node = lambda i, j: i * (ny + 1) + j  # noqa: E731
        corners = np.stack(
            [node(ex, ey), node(ex + 1, ey), node(ex + 1, ey + 1), node(ex, ey + 1)], 1
        )
        self.dofs = np.stack([2 * corners, 2 * corners + 1], 2).reshape(-1, 8)
        self.patch = (ex * px // nx) * py + ey * py // ny
        n_dofs = 2 * (nx + 1) * (ny + 1)
        left = np.array([node(0, j) for j in range(ny + 1)])
        middle, top, bottom = node(nx, ny // 2), node(nx, ny), node(nx, 0)
        if case == "mbb":
            fixed = np.r_[2 * left, 2 * bottom + 1]
            loads = [(node(0, ny), 1, -1.0)]
        else:
            fixed = np.r_[2 * left, 2 * left + 1]
            loads = [(middle, 1, -1.0)]
            if case == "two":
                loads = [(top, 1, -1.0), (bottom, 0, 1.0)]
        self.free = np.setdiff1d(np.arange(n_dofs), fixed)
        self.force = np.zeros((n_dofs, len(loads)))
        for k, (i, axis, value) in enumerate(loads):
            self.force[2 * i + axis, k] = value
        self.rows = np.repeat(self.dofs, 8, 1).ravel()
        self.columns = np.tile(self.dofs, 8).ravel()
        self.n_dofs = n_dofs

    def __call__(self, angles: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the compliance, summed over the load cases, and its gradient."""
        t = np.asarray(angles, float)[self.patch]
        zero = np.zeros_like(t)
        c2, s2, c4, s4 = np.cos(2 * t), np.sin(2 * t), np.cos(4 * t), np.sin(4 * t)
        weights = np.stack([zero + 1, c2, s2, c4, s4], 1)
        slopes = np.stack([zero, -2 * s2, 2 * c2, -4 * s4, 4 * c4], 1)
        values = np.einsum("ek,kij->eij", weights, self.ke).ravel()
        shape = (self.n_dofs, self.n_dofs)
        stiffness = csc_matrix((values, (self.rows, self.columns)), shape)
        factor = splu(stiffness[self.free][:, self.free])
        u = np.zeros_like(self.force)
        u[self.free] = factor.solve(self.force[self.free])
        local = u[self.dofs]
        energy = np.einsum("eic,kij,ejc->ek", local, self.ke, local)
        gradient = -np.bincount(self.patch, (slopes * energy).sum(1), self.n)
        return float((self.force * u).sum()), gradient

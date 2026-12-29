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
"""Dynamic compliance of a beam of fixed mass under a harmonic force.

Euler-Bernoulli elements of rectangular section with a unit width. The variables
are the heights of the segments in [0, 1], scaled to the prescribed mass. The
objective is the logarithm of the amplitude of the displacement under the force,
divided by that of the uniform beam under a static force, with a structural damping.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh
from scipy.linalg import solve

LOW, HIGH = 0.3, 1.7
"""The bounds of the heights before scaling, the height of the uniform beam being 1."""


class HarmonicBeam:
    """The objective and its gradient."""

    def __init__(
        self,
        case: str,
        n_segments: int,
        frequency: float,
        damping: float = 0.02,
        n_elements: int = 40,
    ) -> None:
        """Assemble the matrices.

        Args:
        case: ``clamped`` (force at the free end) or ``simple`` (force at a
            third of the span).
        n_segments: The number of variables.
        frequency: The excitation frequency, divided by the first natural
            frequency of the uniform beam.
        damping: The loss factor of the structure.
        n_elements: The number of finite elements.
        """
        self.n = n_segments
        length = 1.0 / n_elements
        a = length
        self.k = (
            np.array([
                [12, 6 * a, -12, 6 * a],
                [6 * a, 4 * a**2, -6 * a, 2 * a**2],
                [-12, -6 * a, 12, -6 * a],
                [6 * a, 2 * a**2, -6 * a, 4 * a**2],
            ])
            / a**3
        )
        self.m = (
            np.array([
                [156, 22 * a, 54, -13 * a],
                [22 * a, 4 * a**2, 13 * a, -3 * a**2],
                [54, 13 * a, 156, -22 * a],
                [-13 * a, -3 * a**2, -22 * a, 4 * a**2],
            ])
            * a
            / 420
        )
        self.segment = np.arange(n_elements) * n_segments // n_elements
        n_dofs = 2 * (n_elements + 1)
        self.dofs = np.arange(n_elements)[:, None] * 2 + np.arange(4)
        rows, columns = self.dofs[:, :, None], self.dofs[:, None, :]
        self.flat = (rows * n_dofs + columns).ravel()
        if case == "clamped":
            fixed, loaded = [0, 1], n_dofs - 2
        else:
            fixed, loaded = [0, n_dofs - 2], 2 * round(n_elements / 3)
        self.free = np.setdiff1d(np.arange(n_dofs), fixed)
        self.n_dofs, self.loaded = n_dofs, loaded
        self.damping = 1 + 1j * damping
        k, m = self.assemble(np.ones(n_elements))
        self.omega2 = frequency**2 * eigh(k, m, eigvals_only=True)[0]
        force = (self.free == loaded).astype(float)
        self.force = force
        self.reference = force @ solve(k, force)

    def assemble(self, height: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the matrices of stiffness and mass, without the supports."""
        size = self.n_dofs**2
        shape = (self.n_dofs, self.n_dofs)
        k = np.outer(height**3, self.k).ravel()
        m = np.outer(height, self.m).ravel()
        k = np.bincount(self.flat, k, size).reshape(shape)
        m = np.bincount(self.flat, m, size).reshape(shape)
        index = np.ix_(self.free, self.free)
        return k[index], m[index]

    def __call__(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the objective and its gradient."""
        raw = LOW + (HIGH - LOW) * np.asarray(x, float)
        mean = raw.mean()
        height = (raw / mean)[self.segment]
        k, m = self.assemble(height)
        u = np.zeros(self.n_dofs, complex)
        u[self.free] = solve(k * self.damping - self.omega2 * m, self.force)
        value = u[self.loaded]
        local = u[self.dofs]
        stiff = np.einsum("ei,ij,ej->e", local, self.k, local)
        mass = np.einsum("ei,ij,ej->e", local, self.m, local)
        slope = -(3 * height**2 * self.damping * stiff - self.omega2 * mass)
        slope = np.real(np.conj(value) * slope) / abs(value) ** 2
        per_segment = np.bincount(self.segment, slope, self.n)
        gradient = (per_segment - per_segment @ raw / mean / self.n) / mean
        return float(np.log(abs(value) / self.reference)), gradient * (HIGH - LOW)

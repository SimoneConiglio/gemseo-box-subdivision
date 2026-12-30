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
"""Trusses of minimum mass with constraints on the natural frequencies.

The variables, areas and coordinates of nodes, are scaled to [0, 1]. The mass and the
eigenvalues are differentiated analytically, with consistent masses of the bars.

``truss_37``: the bridge of 37 bars, 14 areas and 5 heights; first frequencies above
20, 40 and 60 Hz. ``truss_52``: the dome of 52 bars, 8 areas and 5 coordinates; first
frequency below 15.916 Hz and second one above 28.648 Hz.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh

YOUNG = 2.1e11
DENSITY = 7800.0


class Truss:
    """A truss, whose areas and coordinates are affine in the variables."""

    def __init__(self, nodes, shape, bars, areas, group, fixed, mass, limits) -> None:  # noqa: ANN001, D107
        # nodes: (nodes, axes); shape: (nodes, axes, shape variables);
        # limits: (mode, side, frequency), the side being 1 for a lower bound. The bound
        # of a mode is repeated for the next ones, to handle the crossings of modes.
        self.nodes, self.shape = nodes, shape
        self.bars, self.group = np.array(bars), np.array(group)
        self.area_low, self.area_width = areas
        self.n_s = shape.shape[2]
        # The groups of constant area come last.
        self.n_a = int((self.area_width > 0).sum())
        self.n = self.n_s + self.n_a
        self.dim = nodes.shape[1]
        self.free = np.setdiff1d(np.arange(nodes.size), fixed)
        self.added = mass
        self.limits = limits

    def assemble(self, u):  # noqa: ANN001, ANN201
        """Return the lengths, areas, unit vectors, stiffness and mass matrices."""
        x = self.nodes + self.shape @ u[: self.n_s]
        a = self.area_low.copy()
        a[: self.n_a] += self.area_width[: self.n_a] * u[self.n_s :]
        a = a[self.group]
        d = x[self.bars[:, 1]] - x[self.bars[:, 0]]
        length = np.sqrt((d**2).sum(1) + 1e-12)  # Nodes may coincide.
        k = np.zeros((x.size, x.size))
        m = np.diag(self.added.ravel().astype(float))
        eye = np.eye(self.dim)
        for (i, j), e, s, t in zip(self.bars, d, a, length, strict=True):
            p = np.r_[
                i * self.dim : (i + 1) * self.dim, j * self.dim : (j + 1) * self.dim
            ]
            q = np.r_[-e, e]
            k[np.ix_(p, p)] += YOUNG * s / t**3 * np.outer(q, q)
            m[np.ix_(p, p)] += (
                DENSITY * s * t / 6 * np.kron(np.array([[2.0, 1.0], [1.0, 2.0]]), eye)
            )
        f = self.free
        return length, a, d, k[np.ix_(f, f)], m[np.ix_(f, f)]

    def __call__(self, u):  # noqa: ANN001, ANN204
        """Return the mass, its gradient, the constraints g <= 0 and their Jacobian."""
        length, a, d, k, m = self.assemble(u)
        last = max(mode for mode, _, _ in self.limits)
        values, vectors = eigh(k, m, subset_by_index=(0, last))
        # Derivatives with respect to the area and to the vector of each bar.
        mass = DENSITY * a * length
        full = np.zeros((self.nodes.size, last + 1))
        full[self.free] = vectors
        full = full.reshape(*self.nodes.shape, -1)
        p, q = full[self.bars[:, 0]], full[self.bars[:, 1]]
        w = (d[..., None] * (q - p)).sum(1)
        t = length[:, None]
        square = (p * p + q * q + p * q).sum(1) / 3
        s = a[:, None]
        by_area = YOUNG * w**2 / t**3 - values * DENSITY * t * square
        by_vector = (YOUNG * s * 2 * w / t**3)[:, None] * (q - p) - d[..., None] * (
            3 * YOUNG * s * w**2 / t**5 + values * DENSITY * s * square / t
        )[:, None]
        jac = np.empty((last + 1, self.n))
        relative = self.shape[self.bars[:, 1]] - self.shape[self.bars[:, 0]]
        jac[:, : self.n_s] = np.einsum("eik,eiv->kv", by_vector, relative)
        grad = np.empty(self.n)
        grad[: self.n_s] = np.einsum("e,ei,eiv->v", DENSITY * a / length, d, relative)
        for g in range(self.n_a):
            e = self.group == g
            jac[:, self.n_s + g] = by_area[e].sum(0) * self.area_width[g]
            grad[self.n_s + g] = DENSITY * length[e].sum() * self.area_width[g]
        c, dc = [], []
        for mode, side, frequency in self.limits:
            bound = (2 * np.pi * frequency) ** 2
            c.append(side * (1 - values[mode] / bound))
            dc.append(-side * jac[mode] / bound)
        self.frequencies = np.sqrt(np.maximum(values, 0)) / (2 * np.pi)
        return mass.sum(), grad, np.array(c), np.array(dc)


FIXED_AREA = 4e-3


def truss_37(low: float = -0.5, high: float = 2.5) -> Truss:
    """Return the bridge; the heights are between the two bounds.

    The connectivity and the bounds are those of the public model of A. Khatri
    (github.com/ajayakhatri/truss-analysis-and-optimization).
    """
    nodes = np.zeros((20, 2))
    nodes[1:19, 0] = np.repeat(np.arange(1, 10), 2)
    nodes[19, 0] = 10
    shape = np.zeros((20, 2, 5))
    for v, pair in enumerate(((2, 18), (4, 16), (6, 14), (8, 12), (10,))):
        for i in pair:
            nodes[i, 1] = low
            shape[i, 1, v] = high - low
    bars = (
        "1 3 2 3 3 4 3 5 4 5 5 6 5 7 6 7 7 8 7 9 8 9 9 10 9 11 10 11 10 13 11 13 12 13 "
        "12 15 13 15 14 15 14 17 15 17 16 17 16 19 17 19 18 19 19 20 1 2 2 4 4 6 6 8 8 "
        "10 10 12 12 14 14 16 16 18 18 20"
    )
    bars = np.array(bars.split(), int).reshape(-1, 2) - 1
    group = [*range(14), 11, 12, 10, 8, 9, 7, 5, 6, 4, 2, 3, 1, 0, *[14] * 10]
    added = np.zeros((20, 2))
    added[[1, 3, 5, 7, 9, 11, 13, 15, 17]] = 10
    return Truss(
        nodes,
        shape,
        bars,
        (np.r_[np.full(14, 1e-4), FIXED_AREA], np.r_[np.full(14, 9e-4), 0.0]),
        group,
        [0, 1, 39],
        added,
        ((0, 1, 20.0), (1, 1, 40.0), (2, 1, 60.0), (3, 1, 60.0)),
    )


def truss_52(diagonal: bool = True) -> Truss:
    """Return the dome of 21 nodes, of cyclic symmetry of order 4.

    Rebuilt from its descriptions in the literature: apex, ring of 4 nodes, ring of 8
    nodes and 8 supports on a circle of radius 6 m. The variables are the height of the
    apex, the radius and height of the first ring, and the position of the second ring,
    each within 2 m of its initial value; 50 kg are added at each free node.

    Args:
        diagonal: Whether the horizontal variable of the second ring is the coordinate
            of its nodes at 45 degrees, its radius being that times the square
            root of 2, or the radius itself.
    """
    nodes = np.zeros((21, 3))
    shape = np.zeros((21, 3, 5))
    nodes[0, 2], shape[0, 2, 0] = 4.0, 4.0
    for k in range(4):
        e = np.round([np.cos(k * np.pi / 2), np.sin(k * np.pi / 2)], 12)
        nodes[1 + k, :2], shape[1 + k, :2, 1] = 0.0 * e, 4.0 * e
        nodes[1 + k, 2], shape[1 + k, 2, 2] = 3.7, 4.0
    factor = np.sqrt(2) if diagonal else 1.0
    center = 2 * np.sqrt(2) if diagonal else 4.0
    for k in range(8):
        e = np.array([np.cos(k * np.pi / 4), np.sin(k * np.pi / 4)])
        nodes[5 + k, :2] = factor * (center - 2) * e
        shape[5 + k, :2, 3] = factor * 4 * e
        nodes[5 + k, 2], shape[5 + k, 2, 4] = 2.5, 4.0
        nodes[13 + k, :2] = 6 * e
    bars, group = [], []

    def add(g, pairs) -> None:  # noqa: ANN001
        bars.extend(pairs)
        group.extend([g] * len(pairs))

    four, eight = range(4), range(8)
    add(0, [(0, 1 + k) for k in four])
    add(1, [(1 + k, 5 + 2 * k) for k in four])
    add(2, [(1 + k, 5 + (2 * k + s) % 8) for k in four for s in (1, -1)])
    add(3, [(1 + k, 1 + (k + 1) % 4) for k in four])
    add(4, [(5 + k, 5 + (k + 1) % 8) for k in eight])
    add(5, [(5 + k, 13 + k) for k in eight])
    add(6, [(5 + k, 13 + (k + s) % 8) for k in range(0, 8, 2) for s in (1, -1)])
    add(7, [(5 + k, 13 + (k + s) % 8) for k in range(1, 8, 2) for s in (1, -1)])
    added = np.zeros((21, 3))
    added[:13] = 50
    low = 28.648
    return Truss(
        nodes,
        shape,
        bars,
        (np.full(8, 1e-4), np.full(8, 9e-4)),
        group,
        np.arange(39, 63),
        added,
        ((0, -1, 15.916), (1, 1, low), (2, 1, low), (3, 1, low), (4, 1, low)),
    )


def symmetries(name: str) -> list:
    """Return the matrices of a symmetry group of the dome around the vertical axis."""
    turn = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    mirror = np.diag([1.0, -1.0, 1.0])
    half = turn @ turn
    generators = {
        "4": [turn, mirror],
        "2m": [half, mirror],
        "2": [half],
        "1": [],
    }[name]
    group = [np.eye(3)]
    for g in group:
        for h in generators:
            p = h @ g
            if not any(np.allclose(p, q) for q in group):
                group.append(p)
    return group


def relaxed_dome(name: str) -> Truss:
    """Return the dome of 52 bars whose design has only the symmetries of a group.

    The nodes that a symmetry exchanges move together, the bars too. A node moves by
    2 m along each coordinate that the symmetries leave free.
    """
    dome = truss_52()
    start = dome.nodes + dome.shape @ np.full(5, 0.5)
    group = symmetries(name)
    images = [
        np.array([int(np.argmin(((start - m @ x) ** 2).sum(1))) for x in start])
        for m in group
    ]
    nodes, columns, seen = start.copy(), [], set()
    axes = np.array([[1.0, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, -1, 0]])
    for i in range(13):
        if i in seen:
            continue
        seen.update(int(p[i]) for p in images)
        fixed = np.mean(
            [m for m, p in zip(group, images, strict=True) if p[i] == i], axis=0
        )
        basis: list = []
        for b in axes:
            if np.allclose(fixed @ b, b) and np.linalg.matrix_rank([*basis, b]) > len(
                basis
            ):
                basis.append(b)
        for b in basis:
            column = np.zeros((21, 3))
            for m, p in zip(group, images, strict=True):
                column[p[i]] = 4 * m @ b
            columns.append(column)
            nodes -= column / 2
    pairs = [frozenset(map(int, b)) for b in dome.bars]
    orbit = [
        min(pairs.index(frozenset(int(p[k]) for k in b)) for p in images) for b in pairs
    ]
    _, areas = np.unique(orbit, return_inverse=True)
    n = areas.max() + 1
    return Truss(
        nodes,
        np.stack(columns, axis=2),
        dome.bars,
        (np.full(n, 1e-4), np.full(n, 9e-4)),
        areas,
        np.arange(39, 63),
        dome.added,
        dome.limits,
    )

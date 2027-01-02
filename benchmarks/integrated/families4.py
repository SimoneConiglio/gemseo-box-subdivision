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
"""The problems of ``PROTOCOL4.md``, none used before.

Built like ``families.py``: an instance draws the directions, the shifts and the
coefficients; a function returns its value and its gradient; ``optimum`` is NaN when it is
not known. The functions of class B and C are divided by their standard deviation.
"""

from __future__ import annotations

from functools import cache
from zlib import crc32

import numpy as np
from benchmarks.integrated import families
from benchmarks.problems import PROBLEMS
from benchmarks.problems import Problem
from scipy.interpolate import CubicSpline
from scipy.special import fresnel
from scipy.special import j0
from scipy.special import j1
from scipy.special import logsumexp

SEED = 20290107
FIRST = 9600
"""The seed of a method is this number plus the instance, from 1 to 10."""


def _generator(*key: object) -> np.random.Generator:
    return np.random.default_rng([SEED, crc32(repr(key).encode())])


# Class A: functions of one variable along n directions, value and derivative, on arrays.


def _hump(t):  # noqa: ANN001, ANN202
    return -t * np.sin(t), -np.sin(t) - t * np.cos(t)


def _pair(t):  # noqa: ANN001, ANN202
    return 2 * np.cos(t) + np.cos(2 * t), -2 * np.sin(t) - 2 * np.sin(2 * t)


def _cubic(t):  # noqa: ANN001, ANN202
    e, s = np.exp(-3 * t), np.sin(t)
    return e - s**3, -3 * e - 3 * s**2 * np.cos(t)


def _rational(t):  # noqa: ANN001, ANN202
    a, b = t**2 - 5 * t + 6, t**2 + 1
    return a / b, ((2 * t - 5) * b - 2 * t * a) / b**2


def _packet(t):  # noqa: ANN001, ANN202
    e, c = np.exp(-(t**2) / 4), np.cos(5 * t)
    return -c * e, e * (5 * np.sin(5 * t) + t * c / 2)


def _rings(t):  # noqa: ANN001, ANN202
    u = 4 * t
    small = abs(u) < 1e-3  # noqa: PLR2004
    v = np.where(small, 1.0, u)
    value = np.where(small, u**2 / 6 - 1, -np.sin(v) / v)
    slope = np.where(small, u / 3, (np.sin(v) - v * np.cos(v)) / v**2)
    return value, 4 * slope


def _logs(t):  # noqa: ANN001, ANN202
    a = 6 * np.log(t)
    return np.cos(a) + t / 10, -6 * np.sin(a) / t + 0.1


def _slits(t):  # noqa: ANN001, ANN202
    inner = 1.05 + np.sin(4 * t)
    return np.log(inner) + t**2 / 10, 4 * np.cos(4 * t) / inner + t / 5


def _crests(t):  # noqa: ANN001, ANN202
    inner = 1.05 + np.sin(4 * t)
    return -np.log(inner) + t**2 / 10, -4 * np.cos(4 * t) / inner + t / 5


def _washboard(t):  # noqa: ANN001, ANN202
    return np.sin(3 * t) + 0.15 * t, 3 * np.cos(3 * t) + 0.15


def _stairs(t):  # noqa: ANN001, ANN202
    u = t - 0.24 * np.sin(4 * t)
    return u**2, 2 * u * (1 - 0.96 * np.cos(4 * t))


def _inverse(t):  # noqa: ANN001, ANN202
    return np.sin(8 / t) + 0.2 * t, -8 * np.cos(8 / t) / t**2 + 0.2


def _adsorb(t):  # noqa: ANN001, ANN202
    value = t**-12.0 - 2 * t**-6.0 + 0.3 * np.cos(6 * t)
    return value, -12 * t**-13.0 + 12 * t**-7.0 - 1.8 * np.sin(6 * t)


def _bessel(t):  # noqa: ANN001, ANN202
    return j0(t), -j1(t)


def _fresnel(t):  # noqa: ANN001, ANN202
    return -fresnel(t)[0], -np.sin(np.pi * t**2 / 2)


INTERVALS = {
    "hump": (_hump, 0.0, 10.0),
    "pair": (_pair, -np.pi / 2, 2 * np.pi),
    "cubic": (_cubic, 0.0, 20.0),
    "rational": (_rational, -5.0, 5.0),
    "packet": (_packet, -5.0, 5.0),
    "rings": (_rings, -5.0, 5.0),
    "logs": (_logs, 0.5, 10.0),
    "crests": (_crests, -4.0, 4.0),
    "slits": (_slits, -4.0, 4.0),
    "washboard": (_washboard, 0.0, 10.0),
    "lorentz": (None, 0.0, 1.0),
    "knots": (None, 0.0, 1.0),
    "quartic": (None, -1.8, 1.8),
    "stairs": (_stairs, -4.0, 4.0),
    "barriers": (None, -1.0, 1.0),
    "inverse": (_inverse, 0.4, 3.0),
    "adsorb": (_adsorb, 0.85, 4.0),
    "steps": (None, -4.0, 4.0),
    "bessel": (_bessel, 0.0, 25.0),
    "fresnel": (_fresnel, 0.0, 5.0),
}
A1, A2 = tuple(INTERVALS)[:12], tuple(INTERVALS)[12:]
"""In A2 half of the directions carry a convex quadratic instead of the function."""


class Sum(families.Sum):
    """A sum of functions of one variable along orthogonal directions."""

    def __init__(self, name: str, n: int, instance: int, share: float = 0.0) -> None:  # noqa: D107
        self.n, self.coupling = n, 0.0
        rng = _generator(name, n, instance, share)
        self.function, self.low, self.high = INTERVALS[name]
        width = self.high - self.low
        if self.function is None:
            self.function = getattr(self, "_draw_" + name)(rng)
        self.convex, self.curvatures = np.zeros(n, bool), np.ones(n)
        if name in A2:
            self.convex[rng.permutation(n)[: n // 2]] = True
            grid = np.linspace(self.low, self.high, 2001)
            inside = np.array([self.function(np.full(n, t))[0] for t in grid])
            self.curvatures = 8 * np.ptp(inside, axis=0) / width**2
            self.curvatures *= 10 ** rng.uniform(-1, 1, size=n)
        self.minimizer, self.minima = self._minimize()
        self._bend()
        self.optimum = float(self.terms(self.minimizer)[0].sum())
        self.place = self.low + width * rng.uniform(0.1, 0.9, size=n)
        q, r = np.linalg.qr(rng.normal(size=(n, n)))
        self.rotation = q * np.sign(np.diag(r))
        if share:
            x = rng.uniform(self.low, self.high, size=(4000, n))
            plain = np.array([self(point)[0] for point in x])
            u = (x - self.place) @ self.rotation.T
            product = (u[:, :-1] * u[:, 1:]).sum(1)
            self.coupling = float(
                np.sqrt(share / (1 - share) * plain.var() / product.var())
            )
            self.optimum = float("nan")

    def _draw_lorentz(self, rng):  # noqa: ANN001, ANN202
        c = rng.uniform(0, 1, size=(6, self.n))
        w = rng.uniform(0.01, 0.06, size=(6, self.n))
        h = rng.uniform(0.3, 1, size=(6, self.n))

        def function(t):  # noqa: ANN001, ANN202
            d = (t - c) / w
            e = h / (1 + d**2)
            return -e.sum(0), (2 * e**2 / h * d / w).sum(0)

        return function

    def _draw_knots(self, rng):  # noqa: ANN001, ANN202
        """Draw the heights again where the least point is an end of the interval."""
        knots, grid, heights = np.linspace(0, 1, 9), np.linspace(0, 1, 2001), []
        while len(heights) < self.n:
            y = rng.uniform(0, 1, size=9)
            k = CubicSpline(knots, y, bc_type="natural")(grid).argmin()
            if 0 < k < grid.size - 1:
                heights.append(y)
        spline = CubicSpline(knots, np.array(heights).T, bc_type="natural")
        columns = np.arange(self.n)

        def function(t):  # noqa: ANN001, ANN202
            t = np.asarray(t, float)
            i = np.clip((t * 8).astype(int), 0, 7)
            d, c = t - knots[i], spline.c[:, i, columns]
            value = ((c[0] * d + c[1]) * d + c[2]) * d + c[3]
            return value, (3 * c[0] * d + 2 * c[1]) * d + c[2]

        return function

    def _draw_quartic(self, rng):  # noqa: ANN001, ANN202
        c = rng.uniform(-0.5, 0.5, size=self.n)
        return lambda t: ((t**2 - 1) ** 2 + c * t, 4 * t * (t**2 - 1) + c)

    def _draw_barriers(self, rng):  # noqa: ANN001, ANN202
        c = rng.uniform(-1, 1, size=(4, self.n))
        w = rng.uniform(0.03, 0.12, size=(4, self.n))
        h = rng.uniform(0.2, 1, size=(4, self.n))

        def function(t):  # noqa: ANN001, ANN202
            d = (t - c) / w
            e = h * np.exp(-(d**2) / 2)
            return t**2 + e.sum(0), 2 * t - (e * d / w).sum(0)

        return function

    def _draw_steps(self, rng):  # noqa: ANN001, ANN202
        c = rng.uniform(-3, 3, size=(5, self.n))
        h = rng.uniform(-1, 1, size=(5, self.n))

        def function(t):  # noqa: ANN001, ANN202
            e = np.tanh(8 * (t - c))
            return t**2 / 10 + (h * e).sum(0), t / 5 + (8 * h * (1 - e**2)).sum(0)

        return function


# Class B.


def _largest(values, sharpness):  # noqa: ANN001, ANN202
    """Return the smoothed maximum and its derivatives."""
    total = logsumexp(sharpness * values)
    return total / sharpness, np.exp(sharpness * values - total)


class Mixture:
    """The mean negative log-likelihood of the centers of Gaussians of equal weights."""

    low, high, optimum, spread = -5.0, 5.0, float("nan"), 0.6

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("mixture", n, instance)
        centers = rng.uniform(-4, 4, size=(n // 2, 2))
        self.points = centers[rng.integers(n // 2, size=200)]
        self.points = self.points + self.spread * rng.normal(size=(200, 2))

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        d = np.asarray(x, float).reshape(-1, 2) - self.points[:, None]
        e = -(d**2).sum(2) / (2 * self.spread**2)
        total = logsumexp(e, axis=1, keepdims=True)
        w = np.exp(e - total) / len(d)
        value = np.log(d.shape[1]) - total.mean()
        return float(value), ((w[:, :, None] * d).sum(0) / self.spread**2).ravel()


class Sensors:
    """The places of sensors in a square, from squared distances below 0.5 and 4 anchors."""

    low, high, optimum = 0.0, 1.0, 0.0

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("sensors", n, instance)
        self.solution = rng.uniform(0.05, 0.95, size=n)
        self.anchors, k = rng.uniform(0, 1, size=(4, 2)), n // 2
        every = np.r_[self.solution.reshape(-1, 2), self.anchors]
        i, j = np.triu_indices(k + 4, 1)
        squares = ((every[i] - every[j]) ** 2).sum(1)
        kept = (i < k) & (squares < 0.5**2)
        # a sensor without neighbour is tied to the closest anchor
        for s in set(range(k)) - set(i[kept]) - set(j[kept]):
            own = np.flatnonzero((i == s) & (j >= k))
            kept[own[squares[own].argmin()]] = True
        self.i, self.j, self.squares = i[kept], j[kept], squares[kept]

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        every = np.r_[np.asarray(x, float).reshape(-1, 2), self.anchors]
        d = every[self.i] - every[self.j]
        error = (d**2).sum(1) - self.squares
        gradient, force = np.zeros_like(every), 4 * error[:, None] * d
        np.add.at(gradient, self.i, force)
        np.add.at(gradient, self.j, -force)
        return float((error**2).sum()), gradient[:-4].ravel()


class Phase:
    """A signal from the squared modulus of its Fourier transform at 4 n frequencies."""

    low, high, optimum = -1.0, 1.0, 0.0

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("phase", n, instance)
        self.solution = rng.uniform(-1, 1, size=n)
        angle = 2 * np.pi * np.outer(np.arange(4 * n), np.arange(n)) / (4 * n)
        self.cos, self.sin = np.cos(angle), np.sin(angle)
        self.power = (self.cos @ self.solution) ** 2 + (self.sin @ self.solution) ** 2

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        a, b = self.cos @ x, self.sin @ x
        error = a**2 + b**2 - self.power
        gradient = (error * a) @ self.cos + (error * b) @ self.sin
        return float((error**2).mean()), 4 * gradient / error.size


class Charges:
    """The energy of equal charges on a sphere (Thomson), two angles each.

    An instance changes the seed of the methods only.
    """

    low, high = -np.pi, np.pi
    OPTIMA = {10: 6.474691495, 20: 32.716949460}  # noqa: RUF012
    """The published energies for 5 and 10 charges."""

    def __init__(self, n: int, instance: int) -> None:  # noqa: ARG002, D107
        self.optimum = self.OPTIMA[n]
        self.i, self.j = np.triu_indices(n // 2, 1)

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        a, b = np.asarray(x, float).reshape(-1, 2).T
        sa, ca, sb, cb = np.sin(a), np.cos(a), np.sin(b), np.cos(b)
        place = np.c_[sa * cb, sa * sb, ca]
        d = place[self.i] - place[self.j]
        r = np.maximum(np.sqrt((d**2).sum(1)), 1e-9)
        force, slope = -d / r[:, None] ** 3, np.zeros_like(place)
        np.add.at(slope, self.i, force)
        np.add.at(slope, self.j, -force)
        ga = (slope * np.c_[ca * cb, ca * sb, -sa]).sum(1)
        gb = (slope * np.c_[-sa * sb, sa * cb, 0 * a]).sum(1)
        return float((1 / r).sum()), np.c_[ga, gb].ravel()


class Laminate:
    """The least buckling load of a symmetric laminate, changed of sign.

    The variables are the angles of the plies of a half, from the middle plane. Simply
    supported plate, 16 modes, two cases of biaxial load; the coupling between bending and
    twisting, and between tension and shear, is penalized.
    """

    low, high, optimum = -np.pi / 2, np.pi / 2, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("laminate", n, instance)
        e1, e2, g, v = 181.0, 10.3, 7.17, 0.28
        k = 1 - v**2 * e2 / e1
        q11, q22, q12 = e1 / k, e2 / k, v * e2 / k
        self.u1 = (3 * q11 + 3 * q22 + 2 * q12 + 4 * g) / 8
        self.u2 = (q11 - q22) / 2
        self.u3 = (q11 + q22 - 2 * q12 - 4 * g) / 8
        self.u4 = (q11 + q22 + 6 * q12 - 4 * g) / 8
        self.u5 = (self.u1 - self.u4) / 2
        edges = np.linspace(0, 1, n + 1)
        self.bending, self.tension = np.diff(edges**3), np.diff(edges)
        p, q = (m.ravel() for m in np.meshgrid(np.arange(1, 5), np.arange(1, 5)))
        p = p / rng.uniform(1, 2.5)
        loads = np.c_[np.ones(2), rng.uniform([0.0, 0.5], [0.5, 2.0])]
        load = np.r_[
            loads[0, 0] * p**2 + loads[0, 1] * q**2,
            loads[1, 0] * p**2 + loads[1, 1] * q**2,
        ]
        p, q = np.tile(p, 2), np.tile(q, 2)
        # the load of a mode is linear in the two integrals of cos 2a and cos 4a
        self.fixed = (
            self.u1 * (p**4 + q**4) + 2 * p**2 * q**2 * (self.u4 + 2 * self.u5)
        ) / load
        self.two = self.u2 * (p**4 - q**4) / load
        self.four = self.u3 * (p**4 + q**4 - 6 * p**2 * q**2) / load

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x = np.asarray(x, float)
        s2, c2, s4, c4 = np.sin(2 * x), np.cos(2 * x), np.sin(4 * x), np.cos(4 * x)
        w = self.bending
        loads = self.fixed + self.two * (w @ c2) + self.four * (w @ c4)
        value, e = _largest(-loads, 0.2)
        gradient = (e @ self.two) * w * 2 * s2 + (e @ self.four) * w * 4 * s4
        for weights in (self.bending, self.tension):
            for sign in (1, -1):
                twist = weights @ (self.u2 * s2 / 2 + sign * self.u3 * s4)
                slope = weights * (self.u2 * c2 + sign * 4 * self.u3 * c4)
                value += 0.02 * twist**2
                gradient += 0.04 * twist * slope
        return float(value), gradient


class Dampers:
    """The largest response of a beam, in dB, with tuned masses at given places.

    The variables are, on [0, 1], the logarithms of the frequencies then of the dampings.
    The beam has 6 modes of frequencies 1, 4, 9, ... and is excited and observed at a point.
    """

    low, high, optimum = 0.0, 1.0, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("dampers", n, instance)
        self.k, modes = n // 2, np.arange(1, 7)
        shape = lambda p: np.sqrt(2) * np.sin(np.pi * np.outer(p, modes))  # noqa: E731
        self.at = shape(rng.uniform(0.05, 0.95, size=self.k))
        self.point = shape(rng.uniform(0.1, 0.5, size=1))[0]
        self.masses = rng.uniform(0.5, 1.5, size=self.k) * 0.1 / self.k
        self.w = np.geomspace(0.5, 30, 300)
        own = modes.astype(float) ** 2
        self.bare = own**2 - self.w[:, None] ** 2 + 0.01j * own * self.w[:, None]

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x, k, w = np.asarray(x, float), self.k, self.w[:, None]
        ratio, span = np.log(60), np.log(200)
        f, z = 0.5 * np.exp(ratio * x[:k]), 0.005 * np.exp(span * x[k:])
        stiff = f**2 + 2j * z * f * w
        down = stiff - w**2
        added = -(w**2) * self.masses * stiff / down
        slope = (w**4) * self.masses / down**2
        system = np.einsum("wi,ip,iq->wpq", added, self.at, self.at)
        system[:, range(6), range(6)] += self.bare
        y = np.linalg.solve(system, np.tile(self.point[:, None], (w.size, 1, 1)))[..., 0]
        h, moved = y @ self.point, y @ self.at.T
        level = 20 * np.log10(abs(h) * self.w)
        value, e = _largest(level, 2.0)
        common = -(moved**2) * slope / h[:, None]
        by_f = common * (2 * f**2 + 2j * z * f * w) * ratio
        by_z = common * 2j * z * f * w * span
        factor = 20 / np.log(10) * e
        return float(value), np.r_[factor @ by_f.real, factor @ by_z.real]


class Arm:
    """A planar arm which reaches a point between smooth obstacles; the angles of its joints."""

    low, high, optimum = -1.5, 1.5, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("arm", n, instance)
        angle, radius = rng.uniform(-np.pi, np.pi), rng.uniform(0.4, 0.8)
        self.target = radius * np.array([np.cos(angle), np.sin(angle)])
        far, turn = rng.uniform(0.2, 0.9, size=6), rng.uniform(-np.pi, np.pi, size=6)
        self.obstacles = np.c_[far * np.cos(turn), far * np.sin(turn)]
        self.sizes = rng.uniform(0.05, 0.12, size=6)

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x = np.asarray(x, float)
        angle = np.cumsum(x)
        link = np.c_[np.cos(angle), np.sin(angle)] / x.size
        ends = np.cumsum(link, axis=0)
        points = np.r_[ends, ends - link / 2]
        d = points[:, None] - self.obstacles
        e = np.exp(-(d**2).sum(2) / (2 * self.sizes**2))
        push = -(e / self.sizes**2)[:, :, None] * d
        push = push.sum(1) / x.size * 5
        miss = ends[-1] - self.target
        value = 20 * miss @ miss + 5 * e.sum() / x.size + 0.02 * x @ x
        # the slope of a link gathers the forces after it
        n = x.size
        force = push[:n].copy()
        force[-1] += 40 * miss
        after = np.cumsum(force[::-1], axis=0)[::-1]
        middle = np.cumsum(push[n:][::-1], axis=0)[::-1]
        after = after + middle - push[n:] / 2
        normal = np.c_[-link[:, 1], link[:, 0]]
        turned = (after * normal).sum(1)
        return float(value), np.cumsum(turned[::-1])[::-1] + 0.04 * x


class Path:
    """A path across a square by given numbers of points: its length and its obstacles."""

    low, high, optimum = 0.0, 1.0, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: ARG002, D107
        rng = _generator("path", n, instance)
        self.obstacles = rng.uniform(0.1, 0.9, size=(12, 2))
        self.sizes = rng.uniform(0.04, 0.12, size=12)
        self.heights = rng.uniform(3, 15, size=12)
        self.parts = (np.arange(8) + 0.5) / 8

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        p = np.r_[[[0.0, 0.0]], np.asarray(x, float).reshape(-1, 2), [[1.0, 1.0]]]
        step = np.diff(p, axis=0)
        length = np.sqrt((step**2).sum(1) + 1e-6)
        q = p[:-1, None] + self.parts[:, None] * step[:, None]
        d = q[:, :, None] - self.obstacles
        e = self.heights * np.exp(-(d**2).sum(3) / (2 * self.sizes**2))
        cost = 1 + e.sum(2).mean(1)
        slope = -(e / self.sizes**2)[..., None] * d
        slope = slope.sum(2) * length[:, None, None] / self.parts.size
        along = (cost / length)[:, None] * step
        gradient = np.zeros_like(p)
        gradient[1:] += along + (self.parts[:, None] * slope).sum(1)
        gradient[:-1] += -along + ((1 - self.parts)[:, None] * slope).sum(1)
        return float(length @ cost), gradient[1:-1].ravel()


class Packing:
    """Unequal disks: the smoothed half side of a centered square, and the overlaps."""

    low, high, optimum = -1.5, 1.5, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("packing", n, instance)
        k = n // 2
        self.radii = 1.2 * rng.uniform(0.3, 1, size=k) / np.sqrt(k)
        self.i, self.j = np.triu_indices(k, 1)
        self.sums = self.radii[self.i] + self.radii[self.j]

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        p = np.asarray(x, float).reshape(-1, 2)
        sides = np.r_[p + self.radii[:, None], self.radii[:, None] - p].ravel()
        value, e = _largest(sides, 20.0)
        e = e.reshape(2, -1, 2)
        gradient = e[0] - e[1]
        d = p[self.i] - p[self.j]
        r = np.maximum(np.sqrt((d**2).sum(1)), 1e-12)
        over = np.maximum(self.sums - r, 0)
        force = (-40 * over / r)[:, None] * d
        np.add.at(gradient, self.i, force)
        np.add.at(gradient, self.j, -force)
        return float(value + 20 * (over**2).sum()), gradient.ravel()


class Ladder:
    """A ladder of inductances and capacitances between two unit resistances.

    The variables are the logarithms of their values. The wanted power is 1 in two bands and
    0 elsewhere, over the logarithm of the frequency.
    """

    low, high, optimum = -3.0, 2.0, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: ARG002, D107
        rng = _generator("ladder", n, instance)
        u = np.linspace(-1.5, 2, 80)
        self.w = np.exp(u)
        ends = np.cumsum(rng.uniform(0.4, 0.9, size=3)) - 1.0
        self.wanted = ((u < ends[0]) | ((u > ends[1]) & (u < ends[2]))).astype(float)

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        part = np.exp(np.asarray(x, float))
        n, m = part.size, self.w.size
        # the row (1, 1) times the matrices before an element, then those after times (1, 1)
        left, right = np.ones((2, n + 1, 2, m), complex)
        for k in range(n):
            a, b = left[k]
            s = 1j * self.w * part[k]
            left[k + 1] = (a, a * s + b) if k % 2 == 0 else (a + b * s, b)
        for k in range(n - 1, -1, -1):
            a, b = right[k + 1]
            s = 1j * self.w * part[k]
            right[k] = (a + s * b, b) if k % 2 == 0 else (a, s * a + b)
        total = left[n].sum(0)
        power = 4 / abs(total) ** 2
        error = power - self.wanted
        gradient = np.empty(n)
        for k in range(n):
            i = k % 2
            change = left[k][i] * 1j * self.w * part[k] * right[k + 1][1 - i]
            gradient[k] = (-4 * error * power * (change / total).real).mean()
        return float((error**2).mean()), gradient


class Scaled:
    """A function divided by its standard deviation over 1000 random points."""

    def __init__(self, function, name: str, n: int, instance: int) -> None:  # noqa: ANN001, D107
        self.function = function
        self.low, self.high = function.low, function.high
        rng = _generator("scale", name, n, instance)
        x = rng.uniform(self.low, self.high, size=(1000, n))
        self.scale = float(np.std([function(p)[0] for p in x]))
        self.optimum = function.optimum / self.scale
        for key in ("solution", "rotation"):
            if hasattr(function, key):
                setattr(self, key, getattr(function, key))

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        value, gradient = self.function(x)
        return value / self.scale, gradient / self.scale


OTHERS = {
    "mixture": Mixture,
    "sensors": Sensors,
    "phase": Phase,
    "charges": Charges,
    "laminate": Laminate,
    "dampers": Dampers,
    "arm": Arm,
    "path": Path,
    "packing": Packing,
    "ladder": Ladder,
}
B1, B2 = tuple(OTHERS)[:4], tuple(OTHERS)[4:]
KNOWN = ("sensors", "phase", "charges")
CLASSES = {
    "A": (*A1, *A2),
    "B": (*B1, *B2),
    "C": tuple(f"{p}_coupled_{s}" for p in ("hump", "lorentz") for s in (5, 20)),
}
GROUPS = {"A1": A1, "A2": A2, "B1": B1, "B2": B2, "C": CLASSES["C"]}
NAMES = tuple(p for names in CLASSES.values() for p in names)
SEEDS = tuple(range(FIRST + 1, FIRST + 11))
RUNS = [(p, n, seed) for seed in SEEDS for p in NAMES for n in (10, 20)]


def dimensions(name: str) -> tuple[int, int]:  # noqa: ARG001
    """Return the two dimensions of a problem."""
    return 10, 20


@cache
def build(name: str, n: int, seed: int):  # noqa: ANN201
    """Return the function of a problem for a seed of the methods."""
    instance = seed - FIRST
    if name in OTHERS:
        return Scaled(OTHERS[name](n, instance), name, n, instance)
    if "_coupled_" in name:
        plain, share = name.split("_coupled_")
        return Scaled(Sum(plain, n, instance, int(share) / 100), name, n, instance)
    return Sum(name, n, instance)


def tolerance(name: str, best: float) -> float:
    """Return the distance to the best value within which a run is solved."""
    if name in CLASSES["A"] or name in KNOWN:
        return 1e-4 * max(1, abs(best))
    return 0.01


def register(name: str, n: int, seed: int) -> None:
    """Add an instance to the benchmark problems, under the name of its function."""
    f = build(name, n, seed)
    PROBLEMS[name] = Problem(
        name,
        lambda x: f(x)[0],
        lambda x: f(x)[1],
        f.low,
        f.high,
        lambda n: f.optimum,  # noqa: ARG005
    )

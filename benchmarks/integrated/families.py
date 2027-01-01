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
"""The problems of ``PROTOCOL3.md``, none used before, by families.

An instance draws the directions, the shifts and the coefficients. Every function is called
with a point and returns its value and its gradient. ``optimum`` is NaN when it is not known.
"""

from __future__ import annotations

from functools import cache
from zlib import crc32

import numpy as np
from benchmarks.problems import PROBLEMS
from benchmarks.problems import Problem
from scipy.optimize import minimize
from scipy.optimize import minimize_scalar

SEED = 20280115
FIRST = 9500
"""The seed of a method is this number plus the instance, from 1 to 10."""


def _generator(*key: object) -> np.random.Generator:
    return np.random.default_rng([SEED, crc32(repr(key).encode())])


# Functions of one variable along n directions: value and derivative, on arrays.


def _sines(t):  # noqa: ANN001, ANN202
    w = 10 / 3
    return np.sin(t) + np.sin(w * t), np.cos(t) + w * np.cos(w * t)


def _growing(t):  # noqa: ANN001, ANN202
    value = t * np.sin(t) + t * np.cos(2 * t)
    slope = np.sin(t) + t * np.cos(t) + np.cos(2 * t) - 2 * t * np.sin(2 * t)
    return value, slope


def _damped(t):  # noqa: ANN001, ANN202
    w, e = 2 * np.pi, np.exp(-t)
    return e * np.sin(w * t), e * (w * np.cos(w * t) - np.sin(w * t))


def _bump(t):  # noqa: ANN001, ANN202
    e = np.exp(-(t**2))
    return -(t + np.sin(t)) * e, (2 * t * (t + np.sin(t)) - 1 - np.cos(t)) * e


def _chirp(t):  # noqa: ANN001, ANN202
    return np.cos(t**2) + t / 10, -2 * t * np.sin(t**2) + 0.1


def _ramp(t):  # noqa: ANN001, ANN202
    s, c = np.sin(18 * t), np.cos(18 * t)
    return -(1.4 - 3 * t) * s, 3 * s - 18 * (1.4 - 3 * t) * c


def _slow(t):  # noqa: ANN001, ANN202
    return np.sin(t) + np.sin(2 * t / 3), np.cos(t) + 2 / 3 * np.cos(2 * t / 3)


def _cubes(t):  # noqa: ANN001, ANN202
    s, c = np.sin(t), np.cos(t)
    return s**3 + c**3, 3 * s * c * (s - c)


INTERVALS = {
    "sines": (_sines, 2.7, 7.5),
    "growing": (_growing, 0.0, 10.0),
    "damped": (_damped, 0.0, 4.0),
    "bump": (_bump, -10.0, 10.0),
    "chirp": (_chirp, 0.0, 6.0),
    "wells": (None, 0.0, 1.0),
    "ramp": (_ramp, 0.0, 1.2),
    "slow": (_slow, 3.1, 20.4),
    "cubes": (_cubes, 0.0, 2 * np.pi),
    "sextic": (None, -1.2, 1.2),
}
HALF = ("ramp", "slow", "cubes", "sextic")
"""The functions which give way to a convex quadratic along half of the directions."""


class Sum:
    """A sum of functions of one variable along directions, the rows of ``rotation``.

    ``skewed``: the directions are not orthogonal. ``share``: the part of the variance carried
    by the products of consecutive rotated variables.
    """

    def __init__(self, name, n, instance, skewed=False, share=0.0):  # noqa: ANN001, D107, FBT002
        self.n, self.coupling = n, 0.0
        rng = _generator(name, n, instance, skewed, share)
        self.function, self.low, self.high = INTERVALS[name]
        width = self.high - self.low
        if name == "wells":
            self.centers = rng.uniform(0, 1, size=(6, n))
            self.depths = rng.uniform(0.3, 1, size=(6, n))
            self.widths = rng.uniform(0.02, 0.1, size=(6, n))
            self.function = self._wells
        if name == "sextic":
            self._draw_sextic(rng)
            self.function = self._sextic
        self.convex = np.zeros(n, bool)
        self.curvatures = np.ones(n)
        if name in HALF:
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
        if skewed:
            q = np.linalg.qr(rng.normal(size=(n, n)))[0]
            scales = np.r_[1.0, 3.0, 3 ** rng.uniform(size=n - 2)]
            self.rotation = (q * scales) @ self.rotation
        if share:
            x = rng.uniform(self.low, self.high, size=(4000, n))
            plain = np.array([self(point)[0] for point in x])
            u = (x - self.place) @ self.rotation.T
            product = (u[:, :-1] * u[:, 1:]).sum(1)
            self.coupling = float(
                np.sqrt(share / (1 - share) * plain.var() / product.var())
            )
            self.optimum = float("nan")

    def _wells(self, t):  # noqa: ANN001, ANN202
        d = (t - self.centers) / self.widths
        e = self.depths * np.exp(-(d**2) / 2)
        return -e.sum(0), (e * d / self.widths).sum(0)

    def _draw_sextic(self, rng) -> None:  # noqa: ANN001
        """Draw the roots of the derivatives, at least 0.2 apart; the range is 1 between them."""
        self.values, self.slopes = [], []
        while len(self.values) < self.n:
            roots = np.sort(rng.uniform(-1, 1, size=5))
            if np.diff(roots).min() < 0.2:  # noqa: PLR2004
                continue
            slope = np.polynomial.Polynomial.fromroots(roots)
            value = slope.integ()
            scale = 1 / np.ptp(value(np.linspace(roots[0], roots[-1], 2001)))
            self.values.append(value * scale)
            self.slopes.append(slope * scale)
        self.values = np.array([p.coef for p in self.values]).T
        self.slopes = np.array([p.coef for p in self.slopes]).T

    def _sextic(self, t):  # noqa: ANN001, ANN202
        powers = np.asarray(t) ** np.arange(7)[:, None]
        return (self.values * powers).sum(0), (self.slopes * powers[:6]).sum(0)

    def _raw(self, t):  # noqa: ANN001, ANN202
        value, slope = self.function(t)
        d = t - (self.low + self.high) / 2
        return (
            np.where(self.convex, self.curvatures * d**2 / 2, value),
            np.where(self.convex, self.curvatures * d, slope),
        )

    def _minimize(self):  # noqa: ANN202
        """Return the minimizer and the minimum of each term on the interval."""
        grid = np.linspace(self.low, self.high, 20001)
        values = np.array([self._raw(np.full(self.n, t))[0] for t in grid])
        step, best = grid[1] - grid[0], np.empty(self.n)
        for i, k in enumerate(values.argmin(0)):
            best[i] = minimize_scalar(
                lambda t, i=i: self._raw(np.full(self.n, t))[0][i],
                bounds=(
                    max(self.low, grid[k] - step),
                    min(self.high, grid[k] + step),
                ),
                method="bounded",
                options={"xatol": 1e-12},
            ).x
        return best, self._raw(best)[0]

    def _bend(self) -> None:
        """Curve the extension where it goes down, to stop halfway above the minimum."""
        self.bend = []
        for end, side in ((self.low, -1), (self.high, 1)):
            value, slope = self._raw(np.full(self.n, end))
            gap = np.maximum(value - self.minima, 1e-12)
            self.bend.append(np.where(side * slope < 0, slope**2 / gap, 0.0))

    def terms(self, t):  # noqa: ANN001, ANN201
        """Return the value and the derivative of each term."""
        inside = np.clip(t, self.low, self.high)
        value, slope = self._raw(inside)
        d = t - inside
        bend = np.where(d < 0, *self.bend)
        return value + slope * d + bend * d**2 / 2, slope + bend * d

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        u = self.rotation @ (np.asarray(x, float) - self.place)
        values, slopes = self.terms(self.minimizer + u)
        value = float(values.sum())
        if self.coupling:
            value += self.coupling * float(u[:-1] @ u[1:])
            slopes = slopes.copy()
            slopes[:-1] += self.coupling * u[1:]
            slopes[1:] += self.coupling * u[:-1]
        return value, self.rotation.T @ slopes


class Bowls:
    """The smoothed minimum of 30 quadratics with random axes, on [-5, 5]."""

    low, high, smoothing = -5.0, 5.0, 0.1

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("bowls", n, instance)
        self.centers = rng.uniform(-4, 4, size=(30, n))
        self.levels = np.r_[0.0, rng.uniform(0.5, 5, size=29)]
        widths = 10 ** rng.uniform(0, 1, size=30)
        matrices = []
        for width in widths:
            q = np.linalg.qr(rng.normal(size=(n, n)))[0]
            scales = width * 30 ** (rng.permutation(n) / (n - 1) - 0.5) / n
            matrices.append((q * scales) @ q.T)
        self.matrices = np.array(matrices)
        ends = [
            minimize(
                self,
                c,
                jac=True,
                method="L-BFGS-B",
                options={"ftol": 1e-15, "gtol": 1e-10},
            )
            for c in self.centers
        ]
        best = min(ends, key=lambda r: r.fun)
        self.optimum, self.solution = float(best.fun), best.x

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        d = np.asarray(x, float) - self.centers
        products = np.einsum("kij,kj->ki", self.matrices, d)
        q = self.levels + (d * products).sum(1) / 2
        e = np.exp(-(q - q.min()) / self.smoothing)
        value = q.min() - self.smoothing * np.log(e.sum())
        return float(value), (e / e.sum()) @ products


class Network:
    """The fit of a network of tanh units, 3 inputs, to another one of the same size."""

    low, high, optimum = -5.0, 5.0, 0.0

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("network", n, instance)
        self.units = n // 5
        self.inputs = np.c_[rng.normal(size=(100, 3)), np.ones(100)]
        self.solution = rng.uniform(-3, 3, size=n)
        self.targets, self.scale = 0.0, 1.0
        self.targets = self._output(self.solution)[0]
        self.scale = self.targets.var()

    def _output(self, x):  # noqa: ANN001, ANN202
        k = self.units
        hidden = np.tanh(self.inputs @ x[k:].reshape(k, 4).T)
        return hidden @ x[:k], hidden

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x, k = np.asarray(x, float), self.units
        output, hidden = self._output(x)
        error = output - self.targets
        r = 2 * error / error.size / self.scale
        inner = (r[:, None] * (1 - hidden**2) * x[:k]).T @ self.inputs
        return float((error**2).mean() / self.scale), np.r_[r @ hidden, inner.ravel()]


class Morse:
    """The energy of a cluster, Morse potential of range 6, without its rigid motions.

    The first atom is at the origin, the second on an axis, the third in a plane. An
    instance changes the seed of the methods only.
    """

    low, high = -2.0, 2.0
    OPTIMA = {9: -9.044930, 18: -19.327420}  # noqa: RUF012
    """Structures 5A and 8B of Doye and Wales, arXiv:cond-mat/9709201, table of the energies."""

    def __init__(self, n: int, instance: int) -> None:  # noqa: ARG002, D107
        self.atoms, self.optimum = n // 3 + 2, self.OPTIMA[n]
        free = [(1, 0), (2, 0), (2, 1)]
        free += [(i, j) for i in range(3, self.atoms) for j in range(3)]
        self.rows, self.columns = np.array(free).T

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        position = np.zeros((self.atoms, 3))
        position[self.rows, self.columns] = x
        i, j = np.triu_indices(self.atoms, 1)
        d = position[i] - position[j]
        r = np.sqrt((d**2).sum(1))
        e = np.exp(6 * (1 - r))
        force = (-12 * e * (e - 1) / np.maximum(r, 1e-12))[:, None] * d
        gradient = np.zeros_like(position)
        np.add.at(gradient, i, force)
        np.add.at(gradient, j, -force)
        return float((e * (e - 2)).sum()), gradient[self.rows, self.columns]


class Coating:
    """The mean reflectance, in percent, of a coating whose layers have two alternating indices.

    The variables are the thicknesses in micrometers, at normal incidence on glass.
    """

    low, high, optimum = 0.0, 0.3, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("coating", n, instance)
        high, low = rng.uniform(2.0, 2.4), rng.uniform(1.38, 1.5)
        self.index = np.where(np.arange(n) % 2 == 0, high, low)
        center, half = rng.uniform(0.55, 0.9), rng.uniform(0.15, 0.3)
        self.waves = 2 * np.pi / np.linspace(center - half, center + half, 41)
        self.glass = 1.52

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x, n, m = np.asarray(x, float), self.index.size, self.waves.size
        k = self.waves[:, None] * self.index
        c, s = np.cos(k * x), np.sin(k * x)
        layers, slopes = np.empty((2, n, m, 2, 2), complex)
        for j, v in enumerate(self.index):
            layers[j] = np.array([
                [c[:, j], 1j * s[:, j] / v],
                [1j * v * s[:, j], c[:, j]],
            ]).transpose(2, 0, 1)
            slopes[j] = (
                k[:, j, None, None]
                * np.array([
                    [-s[:, j], 1j * c[:, j] / v],
                    [1j * v * c[:, j], -s[:, j]],
                ]).transpose(2, 0, 1)
            )
        after = [np.tile(np.array([[1.0], [self.glass]], complex), (m, 1, 1))]
        for j in range(n - 1, -1, -1):
            after.append(layers[j] @ after[-1])
        after = after[::-1]
        field = after[0][:, :, 0]
        top, bottom = field[:, 0] - field[:, 1], field[:, 0] + field[:, 1]
        r = top / bottom
        left, gradient = np.tile(np.eye(2, dtype=complex), (m, 1, 1)), np.empty(n)
        for j in range(n):
            d = (left @ slopes[j] @ after[j + 1])[:, :, 0]
            change = (d[:, 0] - d[:, 1] - r * (d[:, 0] + d[:, 1])) / bottom
            gradient[j] = 200 * (r.conj() * change).real.mean()
            left = left @ layers[j]
        return float(100 * (abs(r) ** 2).mean()), gradient


class Array:
    """The side lobes, in dB, of a symmetric linear antenna of 2 n elements.

    The variables are the gaps between the elements, in wavelengths. The maximum of the
    power over the side lobes is smoothed by a norm of order 10.
    """

    low, high, optimum = 0.5, 1.5, float("nan")

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("array", n, instance)
        self.weights = rng.uniform(0.6, 1, size=n)
        self.weights /= self.weights.sum()
        begin = rng.uniform(1, 2) / (2 * n)
        self.angles = 2 * np.pi * np.linspace(begin, 1, 40 * n)

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x = np.asarray(x, float)
        phase = np.outer(self.angles, np.cumsum(x) - x[0] / 2)
        factor = np.cos(phase) @ self.weights
        power = factor**2
        top = power.max()
        q = (power / top) ** 9
        total = (q * power / top).mean()
        value = 10 * np.log10(top) + np.log10(total)
        d = q / top / total / power.size * 2 * factor
        places = -(d * self.angles) @ (np.sin(phase) * self.weights)
        gradient = np.cumsum(places[::-1])[::-1]
        gradient[0] -= places.sum() / 2
        return float(value), gradient * 10 / np.log(10)


class Tones:
    """The fit of sinusoids to a signal: frequencies from 1 to 25, then amplitudes up to 2."""

    low, high, optimum = 0.0, 1.0, 0.0

    def __init__(self, n: int, instance: int) -> None:  # noqa: D107
        rng = _generator("tones", n, instance)
        self.k = n // 2
        self.time = np.linspace(0, 1, 101)
        self.solution = np.r_[
            rng.uniform(0.05, 0.95, size=self.k), rng.uniform(0.15, 0.5, size=self.k)
        ]
        self.signal = self._output(self.solution)[0]
        self.scale = self.signal.var()

    def _output(self, x):  # noqa: ANN001, ANN202
        w = 2 * np.pi * (1 + 24 * x[: self.k])
        angle = np.outer(self.time, w)
        return 2 * np.sin(angle) @ x[self.k :], angle

    def __call__(self, x):  # noqa: ANN001, ANN204
        """Return the value and the gradient."""
        x = np.asarray(x, float)
        output, angle = self._output(x)
        error = output - self.signal
        r = 2 * error / error.size / self.scale
        slope = (r * self.time) @ np.cos(angle) * 2 * x[self.k :] * 48 * np.pi
        return float((error**2).mean() / self.scale), np.r_[
            slope, 2 * r @ np.sin(angle)
        ]


A1 = ("sines", "growing", "damped", "bump", "chirp", "wells")
A2 = HALF
B1 = ("sines_skewed", "chirp_skewed", "wells_skewed")
OTHERS = {
    "bowls": Bowls,
    "network": Network,
    "morse": Morse,
    "coating": Coating,
    "array": Array,
    "tones": Tones,
}
B2, B3 = ("bowls", "network", "morse"), ("coating", "array", "tones")
CLASSES = {
    "A": (*A1, *A2),
    "B": (*B1, *B2, *B3),
    "C": tuple(f"{p}_coupled_{s}" for p in ("wells", "damped") for s in (5, 20, 50)),
}
GROUPS = {"A1": A1, "A2": A2, "B1": B1, "B2": B2, "B3": B3, "C": CLASSES["C"]}
NAMES = tuple(p for names in CLASSES.values() for p in names)
SEEDS = tuple(range(FIRST + 1, FIRST + 11))


def dimensions(name: str) -> tuple[int, int]:
    """Return the two dimensions of a problem."""
    return (9, 18) if name == "morse" else (10, 20)


RUNS = [(p, n, seed) for seed in SEEDS for p in NAMES for n in dimensions(p)]


@cache
def build(name: str, n: int, seed: int):  # noqa: ANN201
    """Return the function of a problem for a seed of the methods."""
    instance = seed - FIRST
    if name in OTHERS:
        return OTHERS[name](n, instance)
    if "_coupled_" in name:
        plain, share = name.split("_coupled_")
        return Sum(plain, n, instance, share=int(share) / 100)
    return Sum(name.removesuffix("_skewed"), n, instance, name.endswith("_skewed"))


def tolerance(name: str, best: float) -> float:
    """Return the distance to the best value within which a run is solved."""
    if name == "coating":
        return 0.01 * abs(best)
    return 0.1 if name == "array" else 1e-4 * max(1, abs(best))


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

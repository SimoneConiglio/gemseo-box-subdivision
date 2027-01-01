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
"""The problems of ``PROTOCOL3.md``, by families fixed before any run.

The same eight functions of one variable are summed along the axes (``separable``), with a
slight rotation or a slight coupling (``slight``) and in fully rotated variables
(``rotated``). Eight other problems have no such structure (``other``).
"""

from __future__ import annotations

from functools import cache
from functools import partial
from zlib import crc32

import numpy as np
from benchmarks.problems import PROBLEMS
from benchmarks.problems import Problem
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

SEED = 20270102
"""The seed of every draw."""

SLIGHT_ANGLE = np.radians(5)
SLIGHT_SHARE = 0.03
"""The largest angle of a slight rotation, and the share of variance of a coupling."""


def _generator(*key: object) -> np.random.Generator:
    return np.random.default_rng([SEED, crc32(repr(key).encode())])


def _sines(t):
    return np.sin(t) + np.sin(10 * t / 3), np.cos(t) + 10 / 3 * np.cos(10 * t / 3)


def _chirped(t):
    a, w = 3 * t - 1.4, 18.0
    return a * np.sin(w * t), 3 * np.sin(w * t) + a * w * np.cos(w * t)


def _slow(t):
    return np.sin(t) + np.sin(2 * t / 3), np.cos(t) + 2 / 3 * np.cos(2 * t / 3)


def _growing(t):
    return -t * np.sin(t), -np.sin(t) - t * np.cos(t)


def _damped(t):
    e, w = np.exp(-t), 2 * np.pi
    return -e * np.sin(w * t), e * (np.sin(w * t) - w * np.cos(w * t))


def _mixed(t):
    value = t * np.sin(t) + t * np.cos(2 * t)
    return value, np.sin(t) + t * np.cos(t) + np.cos(2 * t) - 2 * t * np.sin(2 * t)


def _bowl(t):
    w = 3 * np.pi
    return t**2 - 0.3 * np.cos(w * t), 2 * t + 0.3 * w * np.sin(w * t)


TERMS = {
    "sines": (_sines, 2.7, 7.5),
    "chirped": (_chirped, 0.0, 1.2),
    "slow": (_slow, 3.1, 20.4),
    "growing": (_growing, 0.0, 10.0),
    "damped": (_damped, 0.0, 4.0),
    "mixed": (_mixed, 0.0, 10.0),
    "bowl": (_bowl, -2.0, 2.0),
    "wells": (None, 0.0, 1.0),
}
"""Functions of one variable with their interval; ``wells`` has six drawn wells per variable."""


class Sum:
    """A sum of functions of one variable, in rotated or coupled variables or not.

    Outside its interval a term is continued by a parabola with the same value and slope,
    which stays above the minimum of the term.
    """

    def __init__(self, name: str, n: int, form: str) -> None:  # noqa: D107
        self.n, self.name = n, name
        self.function, self.low, self.high = TERMS[name]
        rng = _generator(name, n)
        if name == "wells":
            self.centers = (np.arange(6)[:, None] + rng.uniform(0.2, 0.8, (6, n))) / 6
            self.depths = rng.uniform(0.3, 1.0, (6, n))
            self.widths = rng.uniform(0.02, 0.05, (6, n))
        grid = np.linspace(self.low, self.high, 20001)
        values = np.array([self._inside(np.full(n, t))[0] for t in grid])
        step, self.minimizer = grid[1] - grid[0], np.empty(n)
        for i, k in enumerate(values.argmin(0)):
            self.minimizer[i] = minimize_scalar(
                lambda t, i=i: self._inside(np.full(n, t))[0][i],
                bounds=(
                    max(self.low, grid[k] - step),
                    min(self.high, grid[k] + step),
                ),
                method="bounded",
                options={"xatol": 1e-12},
            ).x
        least = self._inside(self.minimizer)[0]
        self.optimum = float(least.sum())
        width = self.high - self.low
        self.edges = []
        for end in (self.low, self.high):
            value, slope = self._inside(np.full(n, end))
            gap = np.maximum(value - least, 1e-3)
            bend = np.maximum(slope**2 / (2 * gap), np.ptp(values, axis=0) / width**2)
            self.edges.append((value, slope, bend))
        self.place = self.low + width * rng.uniform(0.1, 0.9, size=n)
        self.rotation, self.coupling = np.eye(n), 0.0
        if form == "rotated":
            q, r = np.linalg.qr(rng.normal(size=(n, n)))
            self.rotation = q * np.sign(np.diag(r))
        elif form == "tilted":
            a = rng.normal(size=(n, n))
            a = (a - a.T) / np.linalg.norm(a - a.T, 2)
            self.rotation = expm(SLIGHT_ANGLE * a)
        elif form == "coupled":
            x = rng.uniform(self.low, self.high, size=(20000, n))
            plain = np.array([self(point)[0] for point in x])
            shift = (x - self.place) / width
            product = (shift[:, :-1] * shift[:, 1:]).sum(1)
            ratio = SLIGHT_SHARE / (1 - SLIGHT_SHARE)
            self.coupling = float(np.sqrt(ratio * plain.var() / product.var()))
            self.optimum = float("nan")

    def _inside(self, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if self.function is not None:
            return self.function(t)
        d = (t - self.centers) / self.widths
        w = self.depths * np.exp(-0.5 * d**2)
        return -w.sum(0), (w * d / self.widths).sum(0)

    def terms(self, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the value and the derivative of each term."""
        value, slope = self._inside(np.clip(t, self.low, self.high))
        for (v, s, b), d in zip(
            self.edges,
            (np.minimum(t - self.low, 0), np.maximum(t - self.high, 0)),
            strict=True,
        ):
            out = d != 0
            value = np.where(out, v + s * d + b * d**2, value)
            slope = np.where(out, s + 2 * b * d, slope)
        return value, slope

    def __call__(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the value and the gradient."""
        shift = np.asarray(x, float) - self.place
        values, slopes = self.terms(self.minimizer + self.rotation @ shift)
        value, gradient = float(values.sum()), self.rotation.T @ slopes
        if self.coupling:
            width = self.high - self.low
            u, c = shift / width, self.coupling
            value += c * float(u[:-1] @ u[1:])
            gradient[:-1] += c * u[1:] / width
            gradient[1:] += c * u[:-1] / width
        return value, gradient


class Scaled:
    """A problem without structure, divided by its spread between quartiles."""

    optimum = float("nan")

    def __init__(self, name: str, n: int) -> None:  # noqa: D107
        self.n, self.scale = n, 1.0
        rng = _generator(name, n)
        self.function = getattr(self, "_" + name)
        getattr(self, "_draw_" + name)(rng, n)
        low, high = BOUNDS[name]
        points = rng.uniform(low, high, (2000, n))
        values = [self(x)[0] for x in points]
        self.scale = float(np.subtract(*np.percentile(values, [75, 25])))

    def __call__(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the value and the gradient."""
        value, gradient = self.function(np.asarray(x, float))
        return float(value) / self.scale, gradient / self.scale

    # A cluster of atoms with the Morse potential of range 6.
    def _draw_morse(self, rng, n):  # noqa: ARG002
        self.atoms = n // 3 + 2
        free = [(1, 0), (2, 0), (2, 1)]
        free += [(i, j) for i in range(3, self.atoms) for j in range(3)]
        self.rows, self.columns = np.array(free).T

    def _morse(self, x):
        position = np.zeros((self.atoms, 3))
        position[self.rows, self.columns] = x
        i, j = np.triu_indices(self.atoms, 1)
        d = position[i] - position[j]
        r = np.sqrt((d**2).sum(1) + 1e-12)
        e = np.exp(6 * (1 - r))
        force = (-12 * e * (e - 1) / r)[:, None] * d
        gradient = np.zeros_like(position)
        np.add.at(gradient, i, force)
        np.add.at(gradient, j, -force)
        return (e * (e - 2)).sum(), gradient[self.rows, self.columns]

    # The places of sensors, from distances to four anchors and between neighbours.
    def _draw_sensors(self, rng, n):
        k = n // 2
        true = rng.uniform(0.05, 0.95, (k, 2))
        self.anchors = rng.uniform(0, 1, (4, 2))
        every = np.vstack([true, self.anchors])
        i, j = np.triu_indices(k + 4, 1)
        d = np.linalg.norm(every[i] - every[j], axis=1)
        keep = (i < k) & (d < 0.5)
        self.i, self.j = i[keep], j[keep]
        self.d = d[keep] * (1 + 0.05 * rng.normal(size=keep.sum()))

    def _sensors(self, x):
        every = np.vstack([x.reshape(-1, 2), self.anchors])
        d = every[self.i] - every[self.j]
        r = np.sqrt((d**2).sum(1) + 1e-12)
        error = r - self.d
        force = (2 * error / r)[:, None] * d
        gradient = np.zeros_like(every)
        np.add.at(gradient, self.i, force)
        np.add.at(gradient, self.j, -force)
        return (error**2).sum(), gradient[:-4].ravel()

    # Coupled rotors with random couplings and fields.
    def _draw_rotors(self, rng, n):
        j = np.triu(rng.normal(size=(n, n)), 1)
        self.couplings = (j + j.T) / np.sqrt(n)
        self.fields, self.phases = rng.uniform(0.2, 1, n), rng.uniform(-np.pi, np.pi, n)

    def _rotors(self, x):
        d, f = x[:, None] - x[None], x - self.phases
        value = -0.5 * (self.couplings * np.cos(d)).sum() - self.fields @ np.cos(f)
        return value, (self.couplings * np.sin(d)).sum(1) + self.fields * np.sin(f)

    # The frequencies and the phases of a sum of sines, from noisy samples.
    def _draw_frequencies(self, rng, n):
        k, self.t = n // 2, np.linspace(0, 1, 60)
        self.amplitudes = rng.uniform(0.5, 1.5, k)
        u = rng.uniform(0.05, 0.95, n)
        self.data = np.zeros(60)
        self.data = self._signal(u)[0] + 0.1 * rng.normal(size=60)

    def _signal(self, u):
        k = u.size // 2
        w, p = 2 * np.pi * (1 + 9 * u[:k]), 2 * np.pi * u[k:]
        angle = w[:, None] * self.t + p[:, None]
        return self.amplitudes @ np.sin(angle), angle

    def _frequencies(self, x):
        signal, angle = self._signal(x)
        error = signal - self.data
        c = 2 * self.amplitudes[:, None] * np.cos(angle) * error
        return error @ error, np.concatenate([
            18 * np.pi * (c @ self.t),
            2 * np.pi * c.sum(1),
        ])

    # A network with one hidden layer fitted to noisy samples.
    def _draw_network(self, rng, n):  # noqa: ARG002
        self.s = np.linspace(-1, 1, 40)
        self.target = np.sin(7 * self.s) * np.exp(-self.s) + 0.05 * rng.normal(size=40)

    def _network(self, x):
        k = (x.size - 1) // 3
        a, b, c = x[:k], x[k : 2 * k], x[2 * k : 3 * k]
        h = np.tanh(a[:, None] * self.s + b[:, None])
        error = c @ h + x[-1] - self.target
        back = 2 * error * c[:, None] * (1 - h**2)
        return error @ error, np.concatenate([
            back @ self.s,
            back.sum(1),
            2 * h @ error,
            [2 * error.sum()],
        ])

    # The phases of an antenna array which shape its beam, the first one being fixed.
    def _draw_antenna(self, rng, n):
        sines = np.linspace(-1, 1, 60)
        self.steering = np.exp(1j * np.pi * np.outer(sines, np.arange(n + 1)))
        middle = rng.uniform(-0.4, 0.4)
        self.beam = np.where(np.abs(sines - middle) < 0.3, np.sqrt(n + 1) * 1.6, 0.0)

    def _antenna(self, x):
        field = self.steering * np.exp(1j * np.append(0, x))
        total = field.sum(1)
        size = np.sqrt(np.abs(total) ** 2 + 1e-9)
        error = size - self.beam
        slope = 2 * error / size
        return error @ error, (slope @ np.real(1j * field * total.conj()[:, None]))[1:]


BOUNDS = {
    "morse": (-2.0, 2.0),
    "sensors": (0.0, 1.0),
    "rotors": (-np.pi, np.pi),
    "frequencies": (0.0, 1.0),
    "network": (-6.0, 6.0),
    "antenna": (-np.pi, np.pi),
}
SLIGHT = {name: ("tilted", "coupled")[i % 2] for i, name in enumerate(TERMS)}
FAMILIES = {
    "separable": tuple(f"{name}_separable" for name in TERMS),
    "slight": tuple(f"{name}_{form}" for name, form in SLIGHT.items()),
    "rotated": tuple(f"{name}_rotated" for name in TERMS),
    "other": (*BOUNDS, "beam_simple_3.6", "beam_clamped_3.6"),
}
TURNED = ()
DIMENSIONS = {"morse": (9, 18), "network": (10, 19)}
SEEDS = range(9501, 9506)
RUNS = [
    (name, n, seed)
    for seed in SEEDS
    for names in FAMILIES.values()
    for name in names
    for n in DIMENSIONS.get(name, (10, 20))
]


@cache
def build(name: str, n: int) -> Sum | Scaled:
    """Return the function of a problem which is not a beam."""
    if name in BOUNDS:
        return Scaled(name, n)
    return Sum(*name.split("_")[:1], n, name.split("_")[1])


def _bounds(name: str) -> tuple[float, float]:
    return BOUNDS[name] if name in BOUNDS else TERMS[name.split("_")[0]][1:]


def register() -> None:
    """Add the problems to the benchmark problems."""
    from benchmarks.problems import _beam_gradient  # noqa: PLC0415
    from benchmarks.problems import _beam_value  # noqa: PLC0415

    for name in {name for names in FAMILIES.values() for name in names}:
        if name.startswith("beam"):
            _, case, frequency = name.split("_")
            value = partial(_beam_value, case, float(frequency))
            gradient = partial(_beam_gradient, case, float(frequency))
            bounds, optimum = (0.0, 1.0), lambda n: float("nan")  # noqa: ARG005
        else:
            value = lambda x, name=name: build(name, x.size)(x)[0]  # noqa: E731
            gradient = lambda x, name=name: build(name, x.size)(x)[1]  # noqa: E731
            bounds = _bounds(name)
            optimum = lambda n, name=name: build(name, n).optimum  # noqa: E731
        PROBLEMS[name] = Problem(name, value, gradient, *bounds, optimum)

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
"""The problems of ``PROTOCOL2.md``, never used before it was written.

The functions of one variable are extended outside their interval by their tangent, which
increases outward, so that their minimum over the line is known. The optimum of a sum, rotated
or not, is then placed at a random point of the domain, away from its center and its bounds.
"""

from __future__ import annotations

from functools import cache
from functools import partial
from zlib import crc32

import numpy as np
from benchmarks.problems import PROBLEMS
from benchmarks.problems import Problem
from scipy.optimize import minimize_scalar

SEED = 20270101
"""The seed of the shifts, of the rotations and of the random functions."""


def _generator(*key: object) -> np.random.Generator:
    return np.random.default_rng([SEED, crc32(repr(key).encode())])


# Functions of one variable: value and derivative, on arrays.


def _shubert(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    j = np.arange(1, 6)[:, None]
    angle = (j + 1) * t + j
    return (j * np.sin(angle)).sum(0), (j * (j + 1) * np.cos(angle)).sum(0)


def _cosine(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    w = 5 * np.pi
    return t**2 - 0.1 * np.cos(w * t), 2 * t + 0.1 * w * np.sin(w * t)


def _gramacy(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    w = 10 * np.pi
    value = np.sin(w * t) / (2 * t) + (t - 1) ** 4
    slope = w * np.cos(w * t) / (2 * t) - np.sin(w * t) / (2 * t**2)
    return value, slope + 4 * (t - 1) ** 3


def _forrester(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a, b = 6 * t - 2, 12 * t - 4
    return a**2 * np.sin(b), 12 * a * np.sin(b) + 12 * a**2 * np.cos(b)


INTERVALS = {
    "shubert": (_shubert, -10.0, 10.0, False),
    "cosine": (_cosine, -1.0, 1.0, False),
    "gramacy": (_gramacy, 0.5, 2.5, True),
    "forrester": (_forrester, 0.0, 1.0, True),
}
"""The function, its interval, and whether it is extended by its tangents."""


class Sum:
    """A sum of functions of one variable, in rotated variables or not."""

    def __init__(self, name: str, n: int, rotated: bool) -> None:  # noqa: D107
        self.n = n
        rng = _generator(name, n)
        if name == "fourier":
            self.low, self.high, self.extended = 0.0, 1.0, False
            self.a = rng.normal(size=(5, n))
            self.phase = rng.uniform(0, 2 * np.pi, size=(5, n))
        else:
            self.function, self.low, self.high, self.extended = INTERVALS[name]
        self.fourier = name == "fourier"
        self.minimizer, self.optimum = self._minimize()
        width = self.high - self.low
        self.place = self.low + width * rng.uniform(0.1, 0.9, size=n)
        self.rotation = np.eye(n)
        if rotated:
            q, r = np.linalg.qr(rng.normal(size=(n, n)))
            self.rotation = q * np.sign(np.diag(r))
        self.coupling = 0.0

    def terms(self, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the value and the derivative of each term."""
        if self.fourier:
            k = 2 * np.pi * np.arange(1, 6)[:, None]
            angle = k * t + self.phase
            return (self.a * np.sin(angle)).sum(0), (self.a * k * np.cos(angle)).sum(0)
        inside = np.clip(t, self.low, self.high) if self.extended else t
        value, slope = self.function(inside)
        return value + slope * (t - inside), slope

    def _minimize(self) -> tuple[np.ndarray, float]:
        """Return the minimizer of each term and the sum of the minima."""
        grid = np.linspace(self.low, self.high, 20001)
        values = np.array([self.terms(np.full(self.n, t))[0] for t in grid])
        step, best = grid[1] - grid[0], np.empty(self.n)
        for i, k in enumerate(values.argmin(0)):
            result = minimize_scalar(
                lambda t, i=i: self.terms(np.full(self.n, t))[0][i],
                bounds=(grid[k] - step, grid[k] + step),
                method="bounded",
                options={"xatol": 1e-12},
            )
            best[i] = result.x
        return best, float(self.terms(best)[0].sum())

    def __call__(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the value and the gradient."""
        shift = np.asarray(x, float) - self.place
        values, slopes = self.terms(self.minimizer + self.rotation @ shift)
        value, gradient = float(values.sum()), self.rotation.T @ slopes
        if self.coupling:
            value += self.coupling * float(shift[:-1] @ shift[1:])
            gradient[:-1] += self.coupling * shift[1:]
            gradient[1:] += self.coupling * shift[:-1]
        return value, gradient


def _coupled(n: int) -> Sum:
    """Return the Fourier sum with a coupling carrying 10 % of the variance."""
    result = Sum("fourier", n, False)
    x = _generator("coupling", n).uniform(size=(20000, n))
    plain = np.array([result(point)[0] for point in x])
    shift = x - result.place
    product = (shift[:, :-1] * shift[:, 1:]).sum(1)
    result.coupling = float(np.sqrt(plain.var() / 9 / product.var()))
    result.optimum = float("nan")
    return result


def _turned(degrees: float, n: int) -> Sum:
    """Return the Fourier sum turned by an angle in consecutive pairs of variables."""
    result = Sum("fourier", n, False)
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    for i in range(0, n - 1, 2):
        result.rotation[i : i + 2, i : i + 2] = [[c, -s], [s, c]]
    return result


class Peaks:
    """The maximum of 50 Gaussian peaks with random axes, on [-5, 5]."""

    def __init__(self, n: int) -> None:  # noqa: D107
        rng = _generator("peaks", n)
        self.optimum = 0.0
        self.centers = rng.uniform(-4, 4, size=(50, n))
        self.heights = np.concatenate([[10.0], np.linspace(1.1, 9.1, 49)])
        self.matrices = []
        for _ in range(50):
            q = np.linalg.qr(rng.normal(size=(n, n)))[0]
            scales = 30 ** (rng.permutation(n) / (n - 1) - 0.5)
            self.matrices.append((q * scales) @ q.T)

    def __call__(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the value and the gradient."""
        d = np.asarray(x, float) - self.centers
        products = np.einsum("kij,kj->ki", np.array(self.matrices), d)
        peaks = self.heights * np.exp(-(d * products).sum(1) / (2 * d.shape[1]))
        k = int(peaks.argmax())
        return float(10 - peaks[k]), peaks[k] * products[k] / d.shape[1]


class Cluster:
    """The Lennard-Jones energy of a cluster, without its rigid motions.

    The first atom is at the origin, the second on an axis, the third in a plane. The
    pair energy is extended by its tangent below a distance of 0.8, far from any minimum.
    """

    OPTIMA = {9: -9.103852, 18: -19.821489}  # noqa: RUF012

    def __init__(self, n: int) -> None:  # noqa: D107
        self.atoms = n // 3 + 2
        self.optimum = self.OPTIMA[n]
        free = [(1, 0), (2, 0), (2, 1)]
        free += [(i, j) for i in range(3, self.atoms) for j in range(3)]
        self.rows, self.columns = np.array(free).T

    def __call__(self, x: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the value and the gradient."""
        position = np.zeros((self.atoms, 3))
        position[self.rows, self.columns] = x
        i, j = np.triu_indices(self.atoms, 1)
        d = position[i] - position[j]
        r = np.sqrt((d**2).sum(1))
        s = np.maximum(r, 0.8)
        slope = 4 * (-12 / s**13 + 6 / s**7)
        value = float((4 * (1 / s**12 - 1 / s**6) + slope * (r - s)).sum())
        force = (slope / np.maximum(r, 1e-12))[:, None] * d
        gradient = np.zeros_like(position)
        np.add.at(gradient, i, force)
        np.add.at(gradient, j, -force)
        return value, gradient[self.rows, self.columns]


@cache
def build(name: str, n: int) -> Sum | Peaks | Cluster:
    """Return the function of a problem."""
    if name == "peaks":
        return Peaks(n)
    if name == "cluster":
        return Cluster(n)
    if name == "fourier_coupled":
        return _coupled(n)
    if name.startswith("fourier_turned_"):
        return _turned(float(name.rsplit("_", 1)[1]), n)
    return Sum(name.removesuffix("_rotated"), n, name.endswith("_rotated"))


SUMS = ("shubert", "cosine", "gramacy", "forrester", "fourier")
FREQUENCIES = ("2.2", "4.5")
CLASS_A = (*SUMS, "fourier_coupled")
CLASS_B = (
    "shubert_rotated",
    "cosine_rotated",
    "gramacy_rotated",
    "fourier_rotated",
    "peaks",
    "cluster",
    *(f"beam_{case}_{f}" for case in ("simple", "clamped") for f in FREQUENCIES),
)
TURNED = tuple(f"fourier_turned_{angle}" for angle in (0, 5, 15, 45))
NO_OPTIMUM = ("fourier_coupled",)
"""The problems, with the beams, whose reference is the best value found."""

DIMENSIONS = {"cluster": (9, 18), **dict.fromkeys(TURNED, (10,))}
SEEDS = range(9401, 9406)
RUNS = [
    (name, n, seed)
    for seed in SEEDS
    for name in (*CLASS_A, *CLASS_B, *TURNED)
    for n in DIMENSIONS.get(name, (10, 20))
]


def _bounds(name: str) -> tuple[float, float]:
    if name == "peaks":
        return -5.0, 5.0
    if name == "cluster":
        return -2.0, 2.0
    key = name.removesuffix("_rotated")
    return INTERVALS[key][1:3] if key in INTERVALS else (0.0, 1.0)


def register() -> None:
    """Add the problems to the benchmark problems."""
    from benchmarks.problems import _beam_gradient  # noqa: PLC0415
    from benchmarks.problems import _beam_value  # noqa: PLC0415

    for name in (*CLASS_A, *CLASS_B, *TURNED):
        if name.startswith("beam"):
            _, case, frequency = name.split("_")
            PROBLEMS[name] = Problem(
                name,
                partial(_beam_value, case, float(frequency)),
                partial(_beam_gradient, case, float(frequency)),
                0.0,
                1.0,
                lambda n: float("nan"),  # noqa: ARG005
            )
            continue
        PROBLEMS[name] = Problem(
            name,
            lambda x, name=name: build(name, x.size)(x)[0],
            lambda x, name=name: build(name, x.size)(x)[1],
            *_bounds(name),
            lambda n, name=name: build(name, n).optimum,
        )

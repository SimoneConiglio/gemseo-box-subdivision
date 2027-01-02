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
"""The problems of the trial of one model per constraint, over the unit cube.

A problem gives its values, objective and constraints ``g <= 0`` together, and its
derivatives together. Names: ``<objective>_<coupling>_<dimension>``, ``truss_10``,
``dome_4``.

Usage: ``problems.py [<name>...]`` checks the gradients by finite differences and
describes the problems.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import pairwise
from sys import argv

import numpy as np
from benchmarks.problems import PROBLEMS
from benchmarks.structure.truss import relaxed_dome

N_CONSTRAINTS = {"styb": 1, "schw": 3, "rast": 5}
OBJECTIVES = {
    "styb": "styblinski_tang_shifted",
    "schw": "schwefel",
    "rast": "rastrigin_shifted",
}
NAMES = [
    *(f"{o}_{c}_10" for o in OBJECTIVES for c in "abc"),
    *(f"{o}_{c}_20" for o in ("styb", "rast") for c in "abc"),
    "truss_10",
    "dome_4",
]
LEVEL = 0.5
"""The constraints at the minimizer of the objective alone, in standard deviations."""


class Analytic:
    """A multimodal objective with smooth constraints."""

    def __init__(self, objective: str, coupling: str, n: int) -> None:  # noqa: D107
        self.n, self.m = n, N_CONSTRAINTS[objective]
        self.budget, self.gradient_cost = 250 * n, 1
        self.base = PROBLEMS[OBJECTIVES[objective]]
        self.low = self.base.lower_bound
        self.width = self.base.upper_bound - self.low
        # The same functions of one variable for the three couplings.
        rng = np.random.default_rng([n, self.m])
        self.slope = rng.normal(size=(self.m, n))
        self.wave = rng.normal(size=(self.m, n)) / 2
        self.phase = rng.uniform(0, 2 * np.pi, (self.m, n))
        product = rng.normal(size=(self.m, n))
        self.product = 2 * product if coupling == "b" else 0 * product
        turn = np.linalg.qr(rng.normal(size=(n, n)))[0]
        self.turn = turn if coupling == "c" else np.eye(n)
        self.f_shift, self.f_scale = 0.0, 1.0
        self.g_shift, self.g_scale = np.zeros(self.m), np.ones(self.m)
        sample = np.random.default_rng(0).uniform(size=(5000, n))
        f = np.array([self.values(u)[0] for u in sample])
        g = np.array([self.values(u)[1] for u in sample])
        self.g_scale = g.std(axis=0)
        # The objectives are sums over the variables, or close to: their minimizer
        # alone is found one variable at a time.
        u = np.full(n, 0.5)
        grid = np.linspace(0, 1, 2001)
        for _ in range(2):
            for j in range(n):
                points = np.repeat(u[None], len(grid), axis=0)
                points[:, j] = grid
                u[j] = grid[np.argmin([self.values(p)[0] for p in points])]
        self.free_minimizer = u
        self.f_shift, self.f_scale = f.mean(), f.std()
        self.g_shift = self.values(u)[1] * self.g_scale - LEVEL * self.g_scale

    def values(self, u: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the objective and the constraints."""
        f = float(self.base.objective(self.low + self.width * u))
        v = self.turn @ (u - 0.5) + 0.5
        g = (self.slope * v + self.wave * np.sin(2 * np.pi * v + self.phase)).sum(1)
        g += self.product @ ((u - 0.5) * (np.roll(u, -1) - 0.5))
        return (f - self.f_shift) / self.f_scale, (g - self.g_shift) / self.g_scale

    def derivatives(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the gradient of the objective and the Jacobian of the constraints."""
        df = self.width * np.ravel(self.base.gradient(self.low + self.width * u))
        v = self.turn @ (u - 0.5) + 0.5
        angle = 2 * np.pi * v + self.phase
        dg = (self.slope + 2 * np.pi * self.wave * np.cos(angle)) @ self.turn
        dg += self.product * (np.roll(u, -1) - 0.5)
        dg += np.roll(self.product, 1, axis=1) * (np.roll(u, 1) - 0.5)
        return df / self.f_scale, dg / self.g_scale[:, None]


class TenBars:
    """The 10-bar truss: lightest 5060.85 lb for these limits in the literature."""

    LOW, RATIO = 0.1, 350.0

    def __init__(self) -> None:  # noqa: D107
        self.n, self.budget, self.gradient_cost = 10, 2500, 1
        a = 360.0
        nodes = np.array([[2 * a, a], [2 * a, 0], [a, a], [a, 0], [0, a], [0, 0]])
        text = "5 3,3 1,6 4,4 2,3 4,1 2,5 4,6 3,3 2,4 1"
        bars = np.array([[int(k) - 1 for k in b.split()] for b in text.split(",")])
        delta = nodes[bars[:, 1]] - nodes[bars[:, 0]]
        self.length = np.linalg.norm(delta, axis=1)
        unit = delta / self.length[:, None]
        # The elongation of each bar per displacement, the supports being removed.
        self.b = np.zeros((10, 12))
        for e, (i, j) in enumerate(bars):
            self.b[e, 2 * i : 2 * i + 2] = -unit[e]
            self.b[e, 2 * j : 2 * j + 2] = unit[e]
        self.b = self.b[:, :8]
        self.load = np.zeros(8)
        self.load[[3, 7]] = -100.0
        self.young = 1e4
        self.m = 36

    def _solve(self, u: np.ndarray) -> tuple:
        area = self.LOW * self.RATIO**u
        stiffness = self.young * area / self.length
        k = (self.b * stiffness[:, None]).T @ self.b
        return area, k, np.linalg.solve(k, self.load)

    def values(self, u: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the mass, in 1000 lb, and the stresses and displacements."""
        area, _, d = self._solve(u)
        stress = self.young * (self.b @ d) / self.length / 25
        return 1e-4 * area @ self.length, np.r_[
            stress - 1, -stress - 1, d / 2 - 1, -d / 2 - 1
        ]

    def derivatives(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the gradient of the objective and the Jacobian of the constraints."""
        area, k, d = self._solve(u)
        slope = area * np.log(self.RATIO)
        forces = self.young * slope / self.length * (self.b @ d)
        dd = -np.linalg.solve(k, self.b.T * forces)
        stress = self.young * (self.b @ dd) / self.length[:, None] / 25
        return 1e-4 * slope * self.length, np.r_[stress, -stress, dd / 2, -dd / 2]


class Dome:
    """The dome of ``dome_trial.py``; an analysis, with its gradients, is one call."""

    def __init__(self) -> None:  # noqa: D107
        self.truss = relaxed_dome("4")
        self.n, self.m = self.truss.n, len(self.truss.limits)
        self.budget, self.gradient_cost = 5000, 0
        self.last = None, None

    def _analyse(self, u: np.ndarray) -> tuple:
        if self.last[0] is None or not np.array_equal(u, self.last[0]):
            self.last = u.copy(), self.truss(u)
        return self.last[1]

    def values(self, u: np.ndarray) -> tuple[float, np.ndarray]:
        """Return the mass, in 100 kg, and the constraints."""
        mass, _, g, _ = self._analyse(u)
        return mass / 100, g

    def derivatives(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return the gradient of the objective and the Jacobian of the constraints."""
        _, slope, _, jacobian = self._analyse(u)
        return slope / 100, jacobian


@lru_cache(4)
def get(name: str):  # noqa: ANN201
    """Return a problem."""
    if name == "truss_10":
        return TenBars()
    if name == "dome_4":
        return Dome()
    objective, coupling, n = name.split("_")
    return Analytic(objective, coupling, int(n))


def check(name: str) -> float:
    """Return the largest relative error of the derivatives against differences."""
    p, rng, worst, h = get(name), np.random.default_rng(1), 0.0, 1e-6
    for _ in range(5):
        u = rng.uniform(0.01, 0.99, p.n)
        df, dg = p.derivatives(u)
        exact = np.vstack([df, dg])
        columns = []
        for e in np.eye(p.n) * h:
            (f1, g1), (f0, g0) = p.values(u + e), p.values(u - e)
            columns.append(np.r_[f1 - f0, g1 - g0] / 2 / h)
        error = abs(np.array(columns).T - exact).max(1) / (1e-3 + abs(exact).max(1))
        worst = max(worst, error.max())
    return worst


def additivity(name: str) -> np.ndarray:
    """Return the share of variance of each constraint that an additive model explains.

    The effects of the variables are those of a sample by conditional means.
    """
    p, rng = get(name), np.random.default_rng(2)
    u = rng.uniform(size=(4000 if name == "dome_4" else 20000, p.n))
    g = np.array([p.values(x)[1] for x in u])
    edges = np.linspace(0, 1, 21)
    share = np.zeros(p.m)
    for j in range(p.n):
        cells = [g[(u[:, j] >= a) & (u[:, j] < b)].mean(0) for a, b in pairwise(edges)]
        share += np.var(cells, axis=0) - g.var(0) * 20 / len(u)
    return share / g.var(0)


if __name__ == "__main__":
    for name in argv[1:] or NAMES:
        p = get(name)
        u = np.random.default_rng(3).uniform(size=(2000, p.n))
        share = np.mean([p.values(x)[1].max() <= 0 for x in u])
        print(
            f"{name:10s} n {p.n} m {p.m} gradient error {check(name):.1e}"
            f" feasible share {share:.4f} additive {additivity(name).round(2)[:6]}",
            flush=True,
        )

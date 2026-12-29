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
"""Rank correlation of the surrogate with the values of boxes not seen."""

# ruff: noqa
import sys, numpy as np, warnings

warnings.filterwarnings("ignore")
from scipy.optimize import minimize
from scipy.stats import spearmanr
from benchmarks.problems import PROBLEMS
from benchmarks.surrogate_master import Surrogate

name, n, m, it = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
p = PROBLEMS[name]
L, W = p.lower_bound, p.upper_bound - p.lower_bound


def val(z):
    lo = L + W * z / m
    b = list(zip(lo, lo + W / m))
    c = lo + W / m / 2
    return minimize(
        lambda x: float(p.objective(x)),
        c,
        jac=lambda x: np.asarray(p.gradient(x), float),
        method="SLSQP",
        bounds=b,
        options=dict(maxiter=it, ftol=1e-9),
    ).fun


def near(z, rng):
    z = z.copy()
    k = rng.integers(1, 3)
    j = rng.choice(n, k, False)
    z[j] = rng.integers(0, m, k)
    return z


A = []
B = []
for t in range(4):
    rng = np.random.default_rng(t)
    Z = np.unique(rng.integers(0, m, (200, n)), axis=0)
    rng.shuffle(Z)
    f = np.array([val(z) for z in Z])
    s = Surrogate("gp", n, m)
    s.fit(Z[:120], f[:120], True)
    A.append(spearmanr(s.predict(Z[120:], 0.0), f[120:])[0])
    # as in a run: the boxes around the best one, after a random descent
    b = Z[np.argmin(f)]
    fb = f.min()
    X = list(Z[:20])
    y = list(f[:20])
    while len(X) < 120:
        z = near(b, rng)
        v = val(z)
        X.append(z)
        y.append(v)
        if v < fb:
            b, fb = z, v
    X, i = np.unique(np.array(X), axis=0, return_index=True)
    y = np.array(y)[i]
    seen = {x.tobytes() for x in X}
    T = [
        z
        for z in np.unique(np.array([near(b, rng) for _ in range(90)]), axis=0)
        if z.tobytes() not in seen
    ]
    g = np.array([val(z) for z in T])
    s = Surrogate("gp", n, m)
    s.fit(X, y, True)
    B.append(spearmanr(s.predict(np.array(T), 0.0), g)[0])
print(
    f"{name:18s} n={n:2d} intervals={m:2d} rank correlation prediction/truth: boxes anywhere {np.median(A):.2f}, around the best {np.median(B):.2f}",
    flush=True,
)

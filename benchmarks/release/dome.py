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
"""Compare the methods on the domes, with constraints on the frequencies.

Every method minimizes the same exact penalty, the mass in units of 100 kg plus ten times
the largest relative violation. The local searches of all the methods are the same: SLSQP
on the equivalent smooth problem, whose violation is a variable. One analysis, which gives the
mass, the frequencies and their gradients, is one unit of the budget.

Variants: ``gp``, ``oa`` or ``tr`` with the options of :mod:`benchmarks.release.algorithm`
(``share=0``: no release), ``frac``: a box takes at most the budget over ``frac``;
``multistart``, ``dirmin_paired``, ``ipop_cmaes``.

Usage: python -m benchmarks.release.dome <out> <variant> <case> <seed>
"""

# ruff: noqa
import json
import sys
import time
import warnings
from contextlib import suppress

import numpy as np
from scipy.optimize import lsq_linear, minimize

from benchmarks import surrogate_master as sm
from benchmarks.structure.screen_truss import CASES

BUDGET = {"dome_4": 5000, "dome_2m": 7500, "dome_2": 18000, "dome_1": 31000}
RHO = 10.0


class Stop(BaseException):
    """The budget is spent."""


class Enough(Exception):
    """The analyses allowed to a box are spent."""


class Model:
    """The penalized truss, with its budget."""

    def __init__(self, case, budget):
        self.truss, self.budget = CASES[case](), budget
        self.n, self.cost, self.best, self.x = self.truss.n, 0, np.inf, None
        self.limit, self.history = budget, []

    def analyse(self, x):
        if self.cost >= self.limit:
            raise Stop
        self.cost += 1
        mass, dm, g, dg = self.truss(x)
        value = mass / 100 + RHO * max(0.0, g.max())
        if value < self.best:
            self.best, self.x = value, x.copy()
            self.history.append((self.cost, value))
        return value, mass / 100, dm / 100, g, dg

    def value(self, x):
        return self.analyse(np.clip(np.asarray(x, float), 0, 1))[0]

    def descend(self, u, lo=0.0, hi=1.0, points=0, width=1.0):
        """Return the best value, its design and the gradient of its Lagrangian."""
        n = self.n
        lo, hi = np.broadcast_to(lo, n), np.broadcast_to(hi, n)
        known, best, count = {}, [np.inf, None, None], [0]

        def f(z):
            x = np.clip(z[:n] * width, lo, hi)
            k = x.tobytes()
            if k not in known:
                if points and count[0] >= points:
                    raise Enough
                count[0] += 1
                known.clear()
                known[k] = self.analyse(x)
                if known[k][0] < best[0]:
                    best[:] = known[k][0], x, known[k]
            return known[k]

        m = len(self.truss.limits)
        u = np.clip(np.asarray(u, float), lo, hi)
        with suppress(Enough, ValueError):
            s0 = max(0.0, f(u / width)[3].max())
            minimize(
                lambda z: f(z)[1] + RHO * z[n],
                np.r_[u / width, s0],
                jac=lambda z: np.r_[f(z)[2] * width, RHO],
                method="SLSQP",
                bounds=[*zip(lo / width, hi / width), (0, None)],
                constraints={
                    "type": "ineq",
                    "fun": lambda z: z[n] - f(z)[3],
                    "jac": lambda z: np.c_[-f(z)[4] * width, np.ones(m)],
                },
                options={"maxiter": 1000, "ftol": 1e-10},
            )
        value, x, (_, _, dm, g, dg) = best
        # Least-squares multipliers of the nearly active constraints, over the free variables.
        a = g > max(0.0, g.max()) - 1e-3
        grad = dm.copy()
        if a.any():
            e = 1e-3 * (hi - lo)
            free = (x > lo + e) & (x < hi - e)
            if free.any():
                grad += lsq_linear(dg[a][:, free].T, -dm[free], (0, RHO)).x @ dg[a]
        return value, x, grad


class Cuts:
    """The master of the outer approximation, with the Hamming correction.

    The slopes are the post-optimal sensitivities of the boxes, those of the Lagrangian.
    The master is solved exactly over the boxes at two changes at most from the best one.
    """

    def __init__(self, A, y, G, m):
        n, self.m = A.shape[1], m
        self.G, self.A, self.off = G, A, y - (G * A).sum(1)
        far = (A[:, None] != A[None]).sum(2)
        gap = self.off[:, None] + G @ A.T - y[None]
        self.rep = np.where(far > 0, gap / np.maximum(far, 1), 0).max(1).clip(0)
        self.top, self.N = (np.median(y) - y.min()) / 2, None

    def pick(self, center, excluded, probe):
        if self.N is None:
            N = sm.neighbours(center, self.m, 2).astype(np.int8)
            self.N = N[[z.astype(np.int64).tobytes() not in excluded for z in N]]
            self.base = self.off[:, None] + self.G @ self.N.T.astype(float)
            self.far = np.array([(a != self.N).sum(1) for a in self.A], np.int16)
            self.open = np.ones(len(self.N), bool)
        slope = self.rep + self.top * probe / 3
        eta = (self.base - slope[:, None] * self.far).max(0)
        i = int(np.argmin(np.where(self.open, eta, np.inf)))
        z = self.N[i]
        # The box chosen is not solved yet: its cut starts at its prediction.
        self.open[i] = False
        self.base = np.concatenate([self.base, np.full((1, len(self.N)), eta[i])])
        self.far = np.concatenate([self.far, (z != self.N).sum(1)[None].astype(np.int16)])
        self.rep = np.append(self.rep, 0.0)
        return z.astype(int)


def subdivide(model, variant, seed):
    """Run the algorithm of :mod:`benchmarks.release.algorithm`."""
    o = dict(kv.split("=") for kv in variant.split(",")[1:])
    master, n, m = variant.split(",")[0], model.n, int(o.get("m", 10))
    share, dist = float(o.get("share", 1)), float(o.get("dist", 0.25))
    points = int(o["pts"]) if "pts" in o else int(model.budget / float(o["frac"]))
    model.limit = model.budget - int(o.get("reserve", 10)) * n
    rng = np.random.default_rng([seed, n])
    Z, F, X, released, won, spent = [], [], {}, set(), [1, 1], [0]
    count = dict(boxes=0, released=0)
    index = lambda x: np.minimum((x * m).astype(int), m - 1)

    def add(z, v, x, g):
        k = z.tobytes()
        if k not in X:
            Z.append(z.copy())
            F.append(v)
            X[k] = (v, x, g)
        elif v < X[k][0]:
            X[k] = (v, x, g)
            F[[q.tobytes() for q in Z].index(k)] = v

    def box(z):
        count["boxes"] += 1
        add(z, *model.descend((z + 0.5) / m, z / m, (z + 1) / m, points, 1 / m))

    def cut(z):
        _, x, g = X[z.tobytes()]
        lo, hi, e = z / m, (z + 1) / m, 1e-6
        return ((x <= lo + e) & (g > 0) & (z > 0)) | (
            (x >= hi - e) & (g < 0) & (z < m - 1)
        )

    def release(z):
        released.add(z.tobytes())
        v, x, _ = X[z.tobytes()]
        c, first = model.cost, count["released"] == 0
        count["released"] += 1
        try:
            w, y, g = model.descend(x)
        finally:
            spent[0] += model.cost - c
        won[0] += w <= min(F) and w < v - 1e-9 * abs(v) and not first
        q = index(y)
        add(q, w, y, g)
        released.add(q.tobytes())

    s = sm.Surrogate("gp", n, m)
    try:
        for z in sm.covering_boxes(
            index(np.random.default_rng(seed).uniform(size=n)), m, 2
        ):
            box(z)
        while True:
            A, y = np.array(Z), np.array(F)
            b = int(np.argmin(y))
            if share > 0:
                U = np.array([X[z.tobytes()][1] for z in Z])
                C = [
                    i
                    for i in np.argsort(y, kind="stable")
                    if Z[i].tobytes() not in released
                    and cut(Z[i]).any()
                    and (
                        i == b
                        or not (
                            (y < y[i])
                            & (np.linalg.norm(U - U[i], axis=1) < dist * np.sqrt(n))
                        ).any()
                    )
                ]
                if C and (C[0] == b or spent[0] < won[0] / sum(won) * model.cost):
                    release(Z[C[0]])
                    continue
            exc, batch = {z.tobytes() for z in Z}, []
            for q in range(4):
                z = None
                if master == "gp":
                    s.fit(A, y, q == 0)
                    if batch:
                        P = np.array(batch)
                        s.fit(
                            np.concatenate([A, P]),
                            np.concatenate([y, s.predict(P, 0.0)]),
                            False,
                        )
                    z, _, _ = sm.cuts_master(
                        s, float(q), exc, list(A[np.argsort(y, kind="stable")[:3]])
                    )
                if master == "oa":
                    if q == 0:
                        cuts = Cuts(A, y, np.array([X[w.tobytes()][2] for w in Z]) / m, m)
                    z = cuts.pick(A[b], exc, q)
                while z is None or z.tobytes() in exc:
                    z = A[b].copy()
                    k = rng.integers(1, 3)
                    z[rng.choice(n, k, False)] = rng.integers(0, m, k)
                z = np.asarray(z, int)
                batch.append(z)
                exc.add(z.tobytes())
            best = model.best
            for z in batch:
                box(z)
            won[1] += model.best < best - 1e-9 * abs(best)
    except Stop:
        pass
    model.limit = model.budget
    count.update(share=round(spent[0] / model.cost, 2), before=model.best)
    with suppress(Stop):
        model.descend(model.x)
    return count


def multistart(model, seed):
    rng, starts = np.random.default_rng(seed), 0
    with suppress(Stop):
        while True:
            starts += 1
            model.descend(rng.uniform(size=model.n))
    return dict(starts=starts)


def dirmin(model, seed):
    from benchmarks import additional_baselines as ab
    from benchmarks.problems import Counter

    problem = type(
        "P",
        (),
        dict(
            lower_bound=0.0,
            upper_bound=1.0,
            objective=staticmethod(model.value),
            gradient=staticmethod(model.value),
        ),
    )()
    starts = [0]

    def search(function, x, **_):
        starts[0] += 1
        model.descend(x)

    ab.minimize = search
    with suppress(Stop):
        ab.execute_dirmin(
            Counter, problem, model.n, seed, 10**9, True, paired_no_center=True
        )
    return dict(starts=starts[0])


def cmaes(model, seed):
    import cma

    with suppress(Stop):
        while True:
            cma.fmin(
                model.value,
                np.random.default_rng(seed).uniform(size=model.n),
                0.25,
                options=dict(
                    bounds=[0, 1], seed=seed, verbose=-9, verb_disp=0, verb_log=0
                ),
                restarts=100,
                incpopsize=2,
            )
            seed += 10**6
    return {}


def run(variant, case, seed, budget=0):
    t = time.time()
    model = Model(case, budget or BUDGET[case])
    if variant == "multistart":
        extra = multistart(model, seed)
    elif variant == "dirmin_paired":
        extra = dirmin(model, seed)
    elif variant == "ipop_cmaes":
        extra = cmaes(model, seed)
    else:
        extra = subdivide(model, variant, seed)
    mass, _, g, _ = model.truss(model.x)
    return dict(
        variant=variant,
        case=case,
        seed=seed,
        best=100 * model.best,
        mass=mass,
        violation=float(g.max()),
        cost=model.cost,
        **extra,
        history=[(c, round(100 * v, 4)) for c, v in model.history[:: max(1, len(model.history) // 40)]],
        t=round(time.time() - t, 1),
    )


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    out, variant, case, seed = sys.argv[1:5]
    r = run(variant, case, int(seed))
    with open(out, "a") as f:
        f.write(json.dumps(r) + "\n")

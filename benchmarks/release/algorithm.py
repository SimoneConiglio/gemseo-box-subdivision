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
"""Box subdivision whose sub-problems release the bounds cutting a basin.

When active bounds of a box hold back the solution of its sub-problem, by the
sign of the post-optimal sensitivity, the bounds are released and the local
optimization goes on over the whole design space. As in MLSL, a box with a better box
nearby is not released, except the best one. The share of the budget of the releases
follows the improvements of the best point obtained by each kind of solve.

Usage: python -m benchmarks.release.algorithm <variant> <problem> <dimension> <seed>
"""

# ruff: noqa
import sys, json, time, warnings, zlib

warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import minimize
from benchmarks.problems import PROBLEMS
from benchmarks import surrogate_master as sm


class Stop(Exception):
    pass


class Enough(Exception):
    """The number of points of a box is reached, as max_iter in GEMSEO."""


class Known(Exception):
    pass


def run(variant, name, n, seed, budget=2500):
    o = dict(kv.split("=") for kv in variant.split(",")[1:])
    master = variant.split(",")[0]
    m = int(o.get("m", 10))
    share = float(o.get("share", 0.5))
    it = int(o.get("it", 10))
    covers = int(o.get("covers", 2))
    reserve = int(o.get("reserve", 0)) * n
    p = PROBLEMS[name]
    L, W = p.lower_bound, p.upper_bound - p.lower_bound
    rng = np.random.default_rng([seed, zlib.crc32(name.encode())])
    st = dict(c=0, best=np.inf, x=None, lim=budget - reserve, rel=0, nrel=0, nbox=0)

    def f(u):
        if st["c"] >= st["lim"]:
            raise Stop
        st["c"] += 1
        v = float(p.objective(L + W * u))
        if v < st["best"]:
            st["best"], st["x"] = v, np.array(u)
        return v

    def g(u):
        if st["c"] >= st["lim"]:
            raise Stop
        st["c"] += 1
        return W * np.asarray(p.gradient(L + W * u), float).ravel()

    pts = int(o.get("pts", 0))
    loc = int(o.get("loc", 0))

    def solve(u, lo, hi, k, stop=0):
        last = {}
        # Width of the unit of the local solver: that of a box, as in the package.
        w = 1 / m if loc > (k > it) else 1.0

        def near(x):
            if stop and any(
                abs(x - y).max() < stop / m and f0 > a
                for (a, y), f0 in ((q, last["v"]) for q in optima)
            ):
                raise Known

        def ff(x):
            x = np.clip(x, lo, hi)
            if pts and last.get("n", 0) >= pts and k <= it:
                raise Enough
            last["n"] = last.get("n", 0) + 1
            v = f(x)
            if v < last.get("v", np.inf):
                last.update(v=v, x=x.copy())
            return v

        def gg(x):
            x = np.clip(x, lo, hi)
            near(x)
            d = g(x)
            last.setdefault("g", {})[x.tobytes()] = d
            return d

        try:
            minimize(
                lambda t: ff(t * w),
                u / w,
                jac=lambda t: w * gg(t * w),
                method="SLSQP",
                bounds=list(zip(lo / w, hi / w)),
                options=dict(maxiter=k, ftol=1e-9),
            )
        except Enough:
            pass
        except Known:
            st["known"] = st.get("known", 0) + 1
            return None
        return last["v"], last["x"], last["g"].get(last["x"].tobytes())

    Z, F = [], []
    X = {}
    released = set()
    optima = []
    gains = [0.0]
    known = int(o.get("known", 0))
    gate = int(o.get("gate", 0))
    inbasin = set()
    dist = float(o.get("dist", 0))
    ad = int(o.get("ad", 0))
    won = [1, 1]
    soft = int(o.get("soft", 0))
    stop = float(o.get("stop", 0))
    index = lambda u: np.minimum((u * m).astype(int), m - 1)

    def add(z, v, x, gr):
        k = z.tobytes()
        if k in X:
            if v < X[k][0]:
                X[k] = (v, x, gr)
                F[[q.tobytes() for q in Z].index(k)] = v
            return
        Z.append(z.copy())
        F.append(v)
        X[k] = (v, x, gr)

    def box(z):
        st["nbox"] += 1
        lo = z / m
        v, x, gr = solve(lo + 0.5 / m, lo, lo + 1 / m, it)
        add(z, v, x, gr)

    def cut(z):
        """Whether an active bound of the box, inside the domain, holds the solution."""
        v, x, gr = X[z.tobytes()]
        if gr is None:
            gr = np.zeros(n)
        lo, hi = z / m, (z + 1) / m
        e = 1e-6
        s = ((x <= lo + e) & (gr > 0) & (z > 0)) | (
            (x >= hi - e) & (gr < 0) & (z < m - 1)
        )
        return s

    def basin(z):
        """Whether the active bounds all hold the solution back from a known optimum."""
        s = cut(z)
        v, x, gr = X[z.tobytes()]
        if not s.any():
            return False
        if soft:
            return any(
                w <= v and (y - x)[s] @ gr[s] < 0 and gr @ (y - x) < 0
                for w, y in optima
            )
        return any(
            w <= v and ((y - x)[s] * -gr[s] > 0).all() and gr @ (y - x) < 0
            for w, y in optima
        )

    def release(z):
        released.add(z.tobytes())
        v, x, _ = X[z.tobytes()]
        c = st["c"]
        st["nrel"] += 1
        try:
            q = solve(x, np.zeros(n), np.ones(n), 1000, stop)
        finally:
            st["rel"] += st["c"] - c
        if q is None:
            inbasin.add(z.tobytes())
            return
        w, y, gr = q
        gains.append(v - w)
        won[0] += w <= min(F) and w < v - 1e-9 * abs(v) and len(optima) > 0
        q = index(y)
        add(q, w, y, gr)
        released.add(q.tobytes())
        optima.append((w, y))

    start = np.random.default_rng(seed).uniform(size=n)
    s = sm.Surrogate("gp", n, m)
    try:
        for z in sm.covering_boxes(index(start), m, covers):
            box(z)
        while True:
            # The bounds of the best box first, then of the best boxes, within a share of the budget.
            if known:
                for z in Z:
                    k = z.tobytes()
                    if k not in released and basin(z):
                        inbasin.add(k)
            if share > 0:
                C = [
                    i
                    for i in np.argsort(F, kind="stable")
                    if Z[i].tobytes() not in released and cut(Z[i]).any()
                ]
                if gate and len(gains) > 3:
                    C = [
                        i
                        for i in C
                        if i == int(np.argmin(F)) or F[i] - max(gains) < min(F)
                    ]
                if known:
                    C = [i for i in C if Z[i].tobytes() not in inbasin]
                b = int(np.argmin(F))
                if dist:
                    # As in MLSL: a box with a better one nearby starts no local search.
                    U = np.array([X[z.tobytes()][1] for z in Z])
                    fF = np.array(F)
                    C = [
                        i
                        for i in C
                        if i == b
                        or not (
                            (fF < fF[i])
                            & (np.linalg.norm(U - U[i], axis=1) < dist * np.sqrt(n))
                        ).any()
                    ]
                if ad:
                    share = won[0] / sum(won)
                if C and C[0] == b:
                    release(Z[b])
                    continue
                if C and st["rel"] < share * st["c"]:
                    release(Z[C[0]])
                    continue
            A = np.array(Z)
            y = np.array(F)
            if known == 2 and inbasin:
                bad = np.array([z.tobytes() in inbasin for z in Z])
                y = np.where(bad, np.maximum(y, np.median(y)), y)
            cur = A[np.argmin(y)]
            exc = {z.tobytes() for z in Z}
            batch = []
            for q in range(4):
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
                        s,
                        float(q),
                        exc,
                        [w for w in A[np.argsort(y, kind="stable")[:3]]],
                    )
                if master == "oa":
                    # The cuts of the outer approximation, with the slopes of the boxes and the
                    # Hamming correction; the master is solved exactly over the trust region.
                    if q == 0:
                        J = np.arange(n)
                        G = (
                            np.array([
                                X[z.tobytes()][2]
                                if X[z.tobytes()][2] is not None
                                else np.zeros(n)
                                for z in A
                            ])
                            / m
                        )
                        off = y - (G * A).sum(1)
                        Hm = (A[:, None] != A[None]).sum(2)
                        lin = off[:, None] + G @ A.T
                        rep = (
                            np
                            .where(Hm > 0, (lin - y[None]) / np.maximum(Hm, 1), -np.inf)
                            .max(1)
                            .clip(0)
                        )
                        N2 = sm.neighbours(cur, m, 2)
                        N2 = N2[[z.tobytes() not in exc for z in N2]]
                        base = off[:, None] + G @ N2.T
                        far = (A[:, None] != N2[None]).sum(2)
                        top = (np.median(y) - y.min()) / 2
                    z = None
                    if len(N2):
                        eta = (base - (rep + top * q / 3)[:, None] * far).max(0)
                        i = int(np.argmin(eta))
                        z = N2[i]
                        keep = np.arange(len(N2)) != i
                        far = np.concatenate([far, (z != N2).sum(1)[None]])[:, keep]
                        base = np.concatenate([base, np.full((1, len(N2)), eta[i])])[
                            :, keep
                        ]
                        N2 = N2[keep]
                        rep = np.append(rep, 0.0)
                if master == "tr" or z is None:
                    while True:
                        z = cur.copy()
                        k = rng.integers(1, 3)
                        j = rng.choice(n, k, False)
                        z[j] = rng.integers(0, m, k)
                        if z.tobytes() not in exc or rng.random() < 0.01:
                            break
                z = np.asarray(z, int)
                batch.append(z)
                exc.add(z.tobytes())
            b0 = st["best"]
            for z in batch:
                box(z)
            won[1] += st["best"] < b0 - 1e-9 * abs(b0)
    except Stop:
        pass
    before = st["best"]
    if reserve:
        st["lim"] = budget
        try:
            solve(st["x"], np.zeros(n), np.ones(n), 1000)
        except Stop:
            pass
    return dict(
        variant=variant,
        problem=name,
        dim=n,
        seed=seed,
        best=st["best"],
        cost=st["c"],
        released=st["nrel"],
        share=round(st["rel"] / st["c"], 2),
        boxes=st["nbox"],
        before=before,
        optima=len(optima),
        inbasin=len(inbasin),
        stopped=st.get("known", 0),
    )


def ref(method, name, n, seed):
    from benchmarks import baselines

    r = baselines.run(method, PROBLEMS[name], n, seed, 2500)
    return dict(variant=method, problem=name, dim=n, seed=seed, best=r.best)


def old(name, n, seed):
    """Run the surrogate master of the paper, with its final optimization."""
    sm.install_design(2)
    sm.install("gp", "cut", 3.0)
    best, cost, _, _ = sm.run_polished(
        "gp_cut_3_2_10_10", PROBLEMS[name], n, seed, 2500, 10, 10
    )
    return dict(problem=name, dim=n, seed=seed, best=float(best), cost=int(cost))


if __name__ == "__main__":
    v, name, n, seed = sys.argv[1:5]
    t = time.time()
    r = (
        old(name, int(n), int(seed))
        if v == "old"
        else ref(v[4:], name, int(n), int(seed))
        if v.startswith("ref:")
        else run(v, name, int(n), int(seed))
    )
    r["variant"] = v
    r["t"] = round(time.time() - t, 1)
    print("\nR " + json.dumps(r), flush=True)

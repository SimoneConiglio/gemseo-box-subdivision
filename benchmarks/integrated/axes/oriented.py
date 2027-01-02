"""The fitted outer approximation in directions of its own, with the domain as linear constraints.

The algorithm is that of ``../algorithm.py`` with the settings of ``../pilots.py``. What changes:

- the regions are bounded by planes ``W x = const``, with one list of places per direction;
- every call is made in the domain: the descents work on the original variables, whose bounds
  are kept, and the planes of a region are linear constraints of its sub-problem;
- the master is a mixed-integer linear program with a point of the domain in the region chosen.

A point is written ``x`` in the original variables and ``v`` in the directions, scaled so that the
domain spans [0, 1] along each of them.
"""
# ruff: noqa
import time
from contextlib import suppress

import numpy as np
from scipy.linalg import cho_factor, cho_solve, cho_solve_banded, cholesky_banded, solveh_banded
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize, minimize_scalar
from scipy.sparse import csr_matrix, bmat

from benchmarks import surrogate_master as sm
from benchmarks.integrated.algorithm import Enough, Stop

INF = np.inf
SMOOTHERS = ((INF, 0.1, 1.0), ("cv", 0, 0), (0.15, 1e-2, 1.0), (0.05, 1e-2, 1.0))
REPAIR = (0, 0, 0.3, 1)
FAR = 0.25
UNIT = 10
"""The gradients are weighted as slopes over a tenth of the range, as along the axes."""


def bands(P):
    """The upper bands of a symmetric matrix, for the solvers of scipy."""
    A = np.zeros((4, len(P)))
    for k in range(4):
        A[3 - k, k:] = np.diag(P, k)
    return A


class Problem:
    """The objective on the domain, with its directions; a value and a gradient cost one call each."""

    def __init__(s, value, gradient, lo, hi, n, W=None, budget=2500):
        s.value, s.gradient, s.lo, s.hi, s.n, s.budget = value, gradient, lo, hi, n, budget
        s.c, s.best, s.x, s.h, s.out = 0, INF, None, [], 0.0
        s.coupling = 1.0  # what the directions leave of the coupling, known from Hessians
        s.target = -INF  # the run ends there: its area and whether it is solved no longer change
        s.data, s.group = [], 0  # every point, its value or None, its gradient or None, its descent
        s.turn(np.eye(n) if W is None else W)

    def turn(s, W):
        s.W, s.turned = W, not np.array_equal(W, np.eye(s.n))
        s.width = np.abs(W).sum(1) * (s.hi - s.lo)
        s.mid = (s.lo + s.hi) / 2

    def X(s, v):
        return s.mid + ((np.asarray(v) - 0.5) * s.width) @ s.W

    def V(s, x):
        return 0.5 + ((np.asarray(x) - s.mid) @ s.W.T) / s.width

    def f(s, x):
        if s.c >= s.budget:
            raise Stop
        s.c += 1
        s.out = max(s.out, float(max((s.lo - x).max(), (x - s.hi).max())))
        y = float(s.value(x))
        if y < s.best:
            s.best, s.x = y, x.copy()
            s.h.append((s.c, y))
            if y <= s.target:
                raise Stop
        s.data.append((x.copy(), y, None, s.group))
        return y

    def g(s, x):
        if s.c >= s.budget:
            raise Stop
        s.c += 1
        g = np.asarray(s.gradient(x), float).ravel()
        s.data.append((x.copy(), None, g, s.group))
        return g

    def slope(s, g):
        """The gradient in the variables v."""
        return s.width * (s.W @ g)

    def place(s, v, a, b):
        """The point of the region a <= v <= b and of the domain closest to v, or None."""
        n, x = s.n, np.clip(s.X(np.clip(v, a, b)), s.lo, s.hi)
        if not s.turned:
            return s.X(np.clip(v, a, b))
        u = s.V(x)
        if (u >= a - 1e-9).all() and (u <= b + 1e-9).all():
            return x
        scale = s.hi - s.lo
        M = s.W / s.width[:, None] * scale
        off = s.V(np.full(n, s.lo))
        t, bounds = (s.X(v) - s.lo) / scale, [(0, 1)] * n
        cons = {"type": "ineq", "fun": lambda q: np.r_[M @ q + off - a, b - M @ q - off], "jac": lambda q: np.r_[M, -M]}
        r = minimize(lambda q: ((q - t) ** 2).sum(), (x - s.lo) / scale, jac=lambda q: 2 * (q - t), bounds=bounds, constraints=cons, method="SLSQP", options={"maxiter": 100, "ftol": 1e-10})
        q = np.clip(r.x, 0, 1)
        u = M @ q + off
        if max((a - u).max(), (u - b).max()) > 1e-7:
            # wider than the tolerance of the master, which may choose a region touching the domain
            r = linprog(np.zeros(n), A_ub=np.r_[-M, M], b_ub=np.r_[off - a, b - off] + 1e-5, bounds=bounds, method="highs")
            if r.x is None:
                return None
            q = np.clip(r.x, 0, 1)
        return s.lo + scale * q


class Cuts:
    """Cuts linear in the one-hot vector, as ``algorithm.Cuts``, with any places of the planes."""

    def __init__(s, n, knots=60):
        s.n = n
        s.X, s.y, s.XG, s.D = [], [], [], []
        s.group, s.groups, s.skill, s.lam = -1, [], np.zeros(n), 0.1
        s.mesh(knots)

    def mesh(s, q):
        """Set the number of equal cells of the splines."""
        s.q, s.N, s.G = q, q + 3, max(240, 4 * q)
        D = np.diff(np.eye(s.N), 2, axis=0)
        s.P = bands(D.T @ D)
        s.t = (np.arange(s.G) + 0.5) / s.G

    def at(s, v, d=0, q=None):
        """The first knot and the four values of the basis, or of its slopes, at points."""
        q = q or s.q
        v = np.asarray(v).clip(0, 1) * q
        k = np.minimum(v.astype(int), q - 1)
        u = v - k
        if d:
            return k, q / UNIT * np.stack([-((1 - u) ** 2) / 2, (3 * u * u - 4 * u) / 2, (-3 * u * u + 2 * u + 1) / 2, u * u / 2], -1)
        return k, np.stack([(1 - u) ** 3, 3 * u**3 - 6 * u * u + 4, -3 * u**3 + 3 * u * u + 3 * u + 1, u**3], -1) / 6

    def profile(s, a, t):
        """The functions of coefficients a at the places t, common to the directions."""
        k, b = s.at(t)
        return np.einsum("jtb,tb->jt", a[:, k[:, None] + np.arange(4)], b)

    def planes(s, edges):
        """Set the places of the planes, one increasing list from 0 to 1 per direction."""
        s.edges, s.m = edges, np.array([len(e) - 1 for e in edges])
        s.M = int(s.m.max())
        s.cell = [np.minimum(np.searchsorted(e, s.t, side="right") - 1, len(e) - 2) for e in edges]
        K = []
        sm_ = lambda d, l: (1 + 5**0.5 * d / l + 5 * d * d / 3 / l / l) * np.exp(-(5**0.5) * d / l)
        for e in edges:
            g = ((e[1:] + e[:-1]) - 1) / 0.9
            d = abs(g[:, None] - g[None])
            lin = np.outer(g, g) + np.outer(g * g, g * g)
            k = [lin, lin + 0.1 * sm_(d, 1.0), lin + sm_(d, 0.6), 0.1 * lin + sm_(d, 0.25)]
            K.append([np.pad(a, (0, s.M - len(g))) for a in k])
        s.K = np.array(K).transpose(1, 0, 2, 3)

    def add(s, v, d):
        s.groups.append(s.group)
        s.XG.append(v.copy())
        s.D.append(d)

    def value(s, v, y):
        s.X.append(v.copy())
        s.y.append(y)

    def normal(s, k, b, w, y, N):
        """The normal equations of one direction: bands and right-hand side."""
        A, r = np.zeros((4, N)), np.zeros(N)
        for i in range(4):
            r += np.bincount(k + i, w * b[:, i] * y, N)
            for l in range(i, 4):
                A[3 - (l - i)] += np.bincount(k + l, w * b[:, i] * b[:, l], N)
        return A, r

    def select(s):
        """The cells and the penalty of the splines which best predict the gradients of other descents.

        ``skill`` is the share of the squared gradient they explain, direction by direction.
        """
        XG, D, g = np.array(s.XG), np.array(s.D) / UNIT, np.array(s.groups)
        fold = np.random.default_rng(0).permutation(g.max() + 1)[g] % 5
        total = (D**2).sum(0) + 1e-300
        best = (-INF, None, None, None)
        for q in (60, 120, 240, 480):
            N, E = q + 3, np.diff(np.eye(q + 3), 2, axis=0)
            P = bands(E.T @ E)
            K, B = s.at(XG, 1, q)
            one = np.zeros_like(P)
            one[3] = 1e-4
            error = np.zeros((6, s.n))
            for j in range(s.n):
                parts = [s.normal(K[fold == h, j], B[fold == h, j], 1.0, D[fold == h, j], N) for h in range(5)]
                A, r = sum(a for a, _ in parts), sum(b for _, b in parts)
                for i in range(6):
                    lam = 10.0 ** (i - 4) * (q / 60) ** 2
                    for h in range(5):
                        te = fold == h
                        w = solveh_banded(A - parts[h][0] + lam * P + one, r - parts[h][1], check_finite=False)
                        error[i, j] += ((((w[K[te, j][:, None] + np.arange(4)] * B[te, j]).sum(1)) - D[te, j]) ** 2).sum()
            for i in range(6):
                score = np.mean(np.maximum(1 - error[i] / total, -1))
                if score > best[0] + 1e-3:
                    best = score, q, 10.0 ** (i - 4) * (q / 60) ** 2, 1 - error[i] / total
        s.score, q, s.lam, s.skill = best
        s.noise = np.sqrt(((1 - s.skill).clip(0) * total) / len(D)) * UNIT
        s.mesh(q)

    def fit(s, c, h, lam, wd=1.0):
        """The coefficients (n, N) of the cut centred at c, in the units of the objective."""
        X, y, XG, D = np.array(s.X), np.array(s.y), np.array(s.XG), np.array(s.D) / UNIT
        n, N = s.n, s.N
        sp = np.median(y) - y.min() + 1e-12
        down = 1 / (1 + ((y - np.median(y)).clip(0) / (3 * sp)) ** 2)
        sc = np.minimum(y, np.median(y) + 3 * sp).std() or 1.0
        if np.isinf(h):
            wv, wg = np.ones(len(X)), np.ones(len(XG))
        else:
            d, g = ((X - c) ** 2).mean(1), ((XG - c) ** 2).mean(1)
            d0 = min(d.min(), g.min())
            wv = np.exp(-(d - d0) / 2 / h / h) + 1e-6
            wg = np.exp(-(g - d0) / 2 / h / h) + 1e-6
        wv = wv * down
        r = (y - wv @ y / wv.sum()) / sc
        KV, BV = s.at(X)
        KG, BG = s.at(XG, 1)
        a, L = np.zeros((n, N)), np.zeros((n, N, len(X)))
        S, left, rows = np.diag(1 / wv) + 1e4, r.copy(), np.arange(len(X))
        for j in range(n):
            A, b = s.normal(KG[:, j], BG[:, j], wd * wg, D[:, j] / sc, N)
            A = A + lam * s.P
            A[3] += 1e-4
            V = np.zeros((N, len(X)))
            for i in range(4):
                V[KV[:, j] + i, rows] = BV[:, j, i]
            F = cholesky_banded(A, check_finite=False)
            a[j], L[j] = cho_solve_banded((F, False), b, check_finite=False), cho_solve_banded((F, False), V, check_finite=False)
            for i in range(4):
                S += BV[:, j, i][:, None] * L[j][KV[:, j] + i]
                left -= BV[:, j, i] * a[j][KV[:, j] + i]
        z = cho_solve(cho_factor((S + S.T) / 2, check_finite=False), left, check_finite=False)
        return sc * (a + L @ z)

    def crossval(s, C, kappa=0):
        """As boxes, with the penalty of least leave-one-out error, in closed form."""
        n, m, y = s.n, s.M, s.F
        J = np.arange(n)
        A = np.eye(m)[s.Z].reshape(len(s.Z), -1)
        y = np.minimum(y, np.median(y) + 2 * (np.median(y) - y.min() + 1e-12))
        r, V, N, best = y - y.mean(), A - A.mean(0), len(y), (INF, None)
        for K0 in s.K:
            VK = np.einsum("ijk,jkl->ijl", V.reshape(N, n, m), K0).reshape(N, -1)
            e, Q = np.linalg.eigh(VK @ V.T)
            e, q = e.clip(0), Q.T @ r
            for lam in 10.0 ** np.arange(-2, 3.1, 0.5):
                a = Q @ (q / (e + lam))
                loo = ((a / ((Q * Q) @ (1 / (e + lam)))) ** 2).mean()
                if loo < best[0]:
                    best = (loo, VK.T @ a, r @ a / N, VK, Q, e + lam, K0)
        w = best[1].reshape(n, m)
        if kappa:
            _, _, v2, VK, Q, ev, K0 = best
            H = (Q.T @ VK) / np.sqrt(ev)[:, None]
            diag = np.einsum("jkk->jk", K0).ravel()
            w = w - kappa * np.sqrt((v2 * (diag - (H * H).sum(0))).clip(0)).reshape(n, m)
        w = np.where(np.arange(m) < s.m[:, None], w, INF)
        return w[None] - w[J, s.region(C)][:, :, None], None

    def region(s, v):
        """The index of the region of points."""
        v = np.atleast_2d(v)
        return np.stack([np.clip(np.searchsorted(e, v[:, j], side="right") - 1, 0, len(e) - 2) for j, e in enumerate(s.edges)], 1)

    def wells(s, j, P):
        """The places of the planes of a direction: the barriers between the wells of its profile.

        A barrier is kept if it is higher than the error made on it: the error on the slope, known
        from other descents, over the distance from the barrier to the higher of its two wells.
        """
        d = np.sign(np.diff(P))
        d[d == 0] = 1
        turn = np.flatnonzero(d[1:] != d[:-1]) + 1
        pts = [i for i in turn]
        if pts and d[pts[0]] < 0:  # the first is a maximum: the edge is a well
            pts = [0, *pts]
        if pts and d[pts[-1]] < 0:
            pts = [*pts, len(P) - 1]
        pts = pts or [int(P.argmin())]  # wells at the even places, barriers at the odd ones
        noise = max(s.noise[j], 1e-3 * (P.max() - P.min()))
        while len(pts) > 1:
            ratio = []
            for i in range(1, len(pts), 2):
                k = max(pts[i - 1], pts[i + 1], key=lambda q: P[q])
                ratio.append((P[pts[i]] - P[k]) / (noise * abs(s.t[pts[i]] - s.t[k])))
            i = int(np.argmin(ratio))
            if ratio[i] >= 1:
                break
            i = 2 * i + 1
            drop = i - 1 if P[pts[i - 1]] > P[pts[i + 1]] else i + 1
            pts = [q for k, q in enumerate(pts) if k not in (i, drop)]
        return np.r_[0.0, s.t[pts[1::2]], 1.0]

    def hulls(s, P, j):
        """For each interval, lines (slope, value at 0) below the profile: its convex envelope."""
        out, e = [], s.edges[j]
        for a, b in zip(e[:-1], e[1:]):
            i = np.flatnonzero((s.t >= a) & (s.t <= b))
            if len(i) and s.skill[j] < 0.5:
                out.append([(0.0, P[i].min())])
                continue
            if len(i) < 2:
                out.append([(0.0, P[min(int((a + b) / 2 * s.G), s.G - 1)])])
                continue
            k = int(P[i].argmin())
            i = np.unique(i[np.r_[np.linspace(0, len(i) - 1, 9).astype(int), k, max(k - 1, 0), min(k + 1, len(i) - 1)]])
            hull = []
            for q in i:
                while len(hull) > 1 and (P[hull[-1]] - P[hull[-2]]) * (s.t[q] - s.t[hull[-2]]) >= (P[q] - P[hull[-2]]) * (s.t[hull[-1]] - s.t[hull[-2]]):
                    hull.pop()
                hull.append(q)
            S = [(P[v] - P[u]) / (s.t[v] - s.t[u]) for u, v in zip(hull[:-1], hull[1:])]
            out.append([(g, P[u] - g * s.t[u]) for g, u in zip(S, hull)])
        return out

    def tables(s, C, cfg):
        """The change of each cut for an interval, and the place of the least value in it."""
        h, lam, wd = cfg
        if h == "cv":
            return s.crossval(C, lam)
        lam = s.lam if np.isinf(h) else lam * (s.q / 60) ** 2
        if np.isinf(h):
            co = [s.fit(None, h, lam, wd)] * len(C)
        else:
            co = [s.fit(c, h, lam, wd) for c in C[:3]]
            co += [co[int(((C[:3] - c) ** 2).sum(1).argmin())] for c in C[3:]]
        T, U, known = [], [], {}
        for c, a in zip(C, co):
            if id(a) not in known:
                P = s.profile(a, s.t)
                Q, Y = np.full((s.n, s.M), INF), np.full((s.n, s.M), 0.5)
                for j in range(s.n):
                    for k in range(s.m[j]):
                        i = np.flatnonzero(s.cell[j] == k)
                        if len(i):
                            b = i[P[j, i].argmin()]
                            Q[j, k], Y[j, k] = P[j, b], s.t[b]
                known[id(a)] = Q, Y
            Q, Y = known[id(a)]
            at = np.diag(s.profile(a, c))
            T.append(Q - at[:, None])
            U.append(Y)
        return np.array(T), np.array(U)


class Search:
    """The outer approximation, or another pilot, on the regions of the domain."""

    def __init__(s, p, edges, pts=6, seed=0, limit=3.0, adapt=False, shape=False, gibbs=False, finish=False):
        s.finish = finish
        s.gibbs, s.adapt, s.shape, s.planned, s.plans = gibbs, adapt, shape, 0, []
        s.p, s.n, s.pts, s.limit = p, p.n, pts, limit
        s.rng = np.random.default_rng([seed, 1])
        s.cuts = Cuts(p.n)
        s.cuts.planes(edges)
        s.Z, s.F, s.X, s.GR, s.rel = [], [], [], [], set()
        s.won, s.spent, s.go, s.turn = [1, 1], 0, True, 0
        s.err = {h: [] for h in SMOOTHERS}
        s.log, s.time = [], 0.0
        for x, y, g, k in p.data:
            s.cuts.group = k
            if g is None:
                s.cuts.value(p.V(x), y)
            else:
                s.cuts.add(p.V(x), p.slope(g))

    edges = property(lambda s: s.cuts.edges)

    def sides(s, z):
        return np.array([e[k] for e, k in zip(s.edges, z)]), np.array([e[k + 1] for e, k in zip(s.edges, z)])

    def descend(s, v, z=None):
        """SLSQP from v: in the region z for a few points, or in the whole domain."""
        p, n = s.p, s.n
        lo, hi, cons = np.full(n, p.lo), np.full(n, p.hi), ()
        if z is None:
            x, scale, points = np.clip(p.X(v), lo, hi), p.hi - p.lo, 0
        else:
            a, b = s.sides(z)
            x, points = p.place(v, a, b), s.pts
            if x is None:
                return None
            scale = float(np.mean((b - a) * p.width))
            if p.turned:
                M = p.W / p.width[:, None] * scale
                off = p.V(np.zeros(n))
                low, up = a > 0, b < 1
                MM = np.r_[M[low], -M[up]]
                mm = np.r_[(off - a)[low], (b - off)[up]]
                u = (b - a).mean()
                cons = {"type": "ineq", "fun": lambda q: (MM @ q + mm) / u, "jac": lambda q: MM / u}
            else:
                lo, hi = p.X(a), p.X(b)
        best, count = [INF, None, None], [0]
        s.cuts.group += 1

        def f(q):
            x = np.clip(q * scale, lo, hi)
            if points and count[0] >= points:
                raise Enough
            count[0] += 1
            y = p.f(x)
            v = p.V(x)
            s.cuts.value(v, y)
            if y < best[0]:
                best[:] = y, v, None
            return y

        def g(q):
            x = np.clip(q * scale, lo, hi)
            d = p.g(x)
            v, dv = p.V(x), p.slope(d)
            s.cuts.add(v, dv)
            if best[1] is not None and (v == best[1]).all():
                best[2] = dv
            return scale * d

        with suppress(Enough):
            minimize(f, x / scale, jac=g, method="SLSQP", bounds=list(zip(lo / scale, hi / scale)), constraints=cons, options=dict(maxiter=points or 1000, ftol=1e-9))
        return best

    def add(s, z, b):
        k = [i for i, q in enumerate(s.Z) if (q == z).all()]
        if not k:
            s.Z.append(np.array(z, int)); s.F.append(b[0]); s.X.append(b[1]); s.GR.append(b[2])
        elif b[0] < s.F[k[0]]:
            s.F[k[0]], s.X[k[0]], s.GR[k[0]] = b
        return b[0]

    def box(s, z, start=None):
        a, b = s.sides(z)
        r = s.descend((a + b) / 2 if start is None else np.clip(start, a, b), z)
        if r is None:
            raise RuntimeError("a region out of the domain was chosen")
        return s.add(z, r)

    def sample(s, k):
        """Points drawn uniformly in the domain, as v."""
        return s.p.V(s.rng.uniform(s.p.lo, s.p.hi, (k, s.n)))

    def design(s, start):
        """Regions of the domain which cover the intervals, as many as the most intervals."""
        c = s.cuts
        if not s.p.turned and (c.m == c.M).all():
            for z in sm.covering_boxes(c.region(s.p.V(start))[0], c.M, 1):
                s.box(z)
            return
        C = np.unique(c.region(s.sample(20000)), axis=0)
        C = C[s.rng.permutation(len(C))]
        z, left = c.region(s.p.V(start))[0], np.ones((s.n, c.M), bool)
        J = np.arange(s.n)
        for _ in range(c.M):
            s.box(z)
            left[J, z] = False
            z = C[left[J, C].sum(1).argmax()]
            if any((z == q).all() for q in s.Z):
                break

    def probe(s):
        """Gradients at random points of the domain, as long as the profiles they give predict.

        50 of them tell whether a sum of functions of one variable along the directions predicts
        the gradient elsewhere. If it does, or if the Hessians have no coupling left, which says
        the same, their number is doubled until 95 % of the squared gradients are explained,
        within a quarter of the budget.
        """
        p, c, count = s.p, s.cuts, 50
        if not c.X:
            c.group += 1
            x = s.rng.uniform(p.lo, p.hi, s.n)
            c.value(p.V(x), p.f(x))
        while True:
            for x in s.rng.uniform(p.lo, p.hi, (count, s.n)):
                c.group += 1
                c.add(p.V(x), p.slope(p.g(x)))
            s.plan()
            if c.score < (0.5 if p.coupling > 1e-3 else 0) or c.score >= 0.95 or p.c > p.budget / 4:
                return
            count = len(c.XG)

    def known(s, ends):
        """Keep the solutions of descents as those of their regions."""
        for y, x in ends:
            v = s.p.V(x)
            z = s.cuts.region(v)[0]
            s.add(z, [y, v, None])
            s.rel.add(z.tobytes())

    def held(s, i):
        """Whether the domain allows a descent through a plane which bounds the solution."""
        g, v, z = s.GR[i], s.X[i], s.Z[i]
        if g is None:
            return False
        a, b = s.sides(z)
        e = 1e-5 if s.p.turned else 1e-7
        low, up = (v <= a + e) & (g > 0) & (z > 0), (v >= b - e) & (g < 0) & (z < s.cuts.m - 1)
        if not s.p.turned or not (low | up).any():
            return bool((low | up).any())
        p = s.p
        gx = p.W.T @ (g / p.width)
        x = p.X(v)
        step = 1e-3 * (p.hi - p.lo) / (abs(gx).max() + 1e-300)
        d = p.V(np.clip(x - step * gx, p.lo, p.hi)) - v
        return bool((low & (d < -1e-7)).any() or (up & (d > 1e-7)).any())

    def release(s, i):
        s.rel.add(s.Z[i].tobytes())
        c, y = s.p.c, s.F[i]
        try:
            b = s.descend(s.X[i])
        finally:
            s.spent += s.p.c - c
        q = s.cuts.region(b[1])[0]
        s.won[0] += b[0] <= min(s.F) and b[0] < y - 1e-9 * abs(y)
        s.add(q, b)
        s.rel.add(q.tobytes())

    def due(s):
        """Run the descent due, if any."""
        y, U = np.array(s.F), np.array(s.X)
        best = int(y.argmin())
        promising = np.zeros(len(y), bool)
        if s.finish and s.planned and (s.cuts.skill >= 0.5).any():
            # regions left after a few points, where the profiles expect better than the best point
            T = s.cuts.tables(U[[best]], (INF, 0.1, 1.0))[0][0]
            promising = T[np.arange(s.n), np.array(s.Z)].sum(1) < -1e-6 * abs(y[best])
        for i in np.argsort(y, kind="stable"):
            if s.Z[i].tobytes() in s.rel:
                continue
            if i != best:
                near = (y < y[i]) & (np.linalg.norm((U - U[i]) * s.metric, axis=1) < FAR * np.sqrt(s.n))
                if not promising[i] and (not s.held(i) or near.any()):
                    continue
                if s.spent >= s.won[0] / sum(s.won) * s.p.c:
                    return False
            s.release(i)
            return True
        return False

    @property
    def metric(s):
        """Distances are those of the original variables."""
        return s.p.width / (s.p.hi - s.p.lo)

    def master(s, vc, R, known, **options):
        """The region of the domain, not solved yet, with the least of the largest cuts."""
        n, c = s.n, s.cuts
        J = np.arange(n)
        # parallel cuts reduce to one
        ok = np.arange(c.M) < c.m[:, None]
        R0 = np.where(ok, R, 0)
        D = np.where(ok, R0 - R0[:, :, :1], 0)
        if np.abs(D - D[:1]).max() < 1e-9 * (np.abs(D).max() + 1e-300):
            k = int((vc + R0[:, :, 0].sum(1)).argmax())
            vc, R0, R = vc[k : k + 1], R0[k : k + 1], R[k : k + 1]
        if s.gibbs and len(vc) == 1:
            return s.anneal(np.array([R0[0, j][c.cell[j]] for j in range(n)]), known)[0]
        S = c.region(s.sample(4000))
        val = np.max([v + r[J, S].sum(1) for v, r in zip(vc, R0)], axis=0)
        fall = next((S[i] for i in np.argsort(val) if S[i].tobytes() not in known), None)
        js, ks = np.nonzero(ok)
        N, K = len(js), len(vc)
        unit = np.abs(R0).max() + 1e-300
        ref = vc.max()
        one = csr_matrix((np.ones(N), (js, np.arange(N))), (n, N))
        a = np.array([s.edges[j][k] for j, k in zip(js, ks)])
        b = np.array([s.edges[j][k + 1] for j, k in zip(js, ks)])
        A, B = (csr_matrix((q, (js, np.arange(N))), (n, N)) for q in (a, b))
        M = s.p.W / s.p.width[:, None] * (s.p.hi - s.p.lo)
        off = s.p.V(np.full(n, s.p.lo))
        pos = np.full((n, c.M), -1)
        pos[js, ks] = np.arange(N)
        E = np.array([np.frombuffer(q, dtype=int) for q in known])
        G = csr_matrix((np.ones(E.size), (np.repeat(np.arange(len(E)), n), pos[J, E].ravel())), (len(E), N))
        cut = csr_matrix(R0[:, js, ks] / unit)
        Mat = bmat([[one, None, None], [-A, csr_matrix(M), None], [B, csr_matrix(-M), None], [G, None, None], [cut, None, csr_matrix(-np.ones((K, 1)))]]).tocsr()
        low = np.r_[np.ones(n), -off, off, np.full(len(E), -INF), np.full(K, -INF)]
        up = np.r_[np.ones(n), np.full(2 * n, INF), np.full(len(E), n - 1.0), -(vc - ref) / unit]
        t = time.time()
        r = milp(np.r_[np.zeros(N + n), 1.0], integrality=np.r_[np.ones(N), np.zeros(n + 1)], bounds=Bounds(np.r_[np.zeros(N + n), -1e4], np.r_[np.ones(N + n), 1e4]), constraints=LinearConstraint(Mat, low, up), options=dict(time_limit=s.limit, mip_rel_gap=1e-3) | options)
        s.log.append((r.status, time.time() - t))
        if r.x is None:
            return fall
        z = np.zeros(n, int)
        on = r.x[:N] > 0.5
        z[js[on]] = ks[on]
        if z.tobytes() in known:
            return fall
        zv = max(v + q[J, z].sum() for v, q in zip(vc, R0))
        if fall is not None and zv > val.min() + 1e-9 and max(v + q[J, fall].sum() for v, q in zip(vc, R0)) < zv:
            return fall
        return z

    def plan(s):
        """Place the planes again, from the profile of each direction where it predicts.

        A direction whose profile does not explain half of the squared gradients of other descents
        keeps ten equal intervals. The regions whose solution is not held by their bounds are
        kept, with the best one, under their new index.
        """
        c = s.cuts
        s.planned = len(c.XG)
        c.select()
        good = c.skill >= 0.5
        if not good.any():
            c.lam = 0.1
            c.mesh(60)
        P = c.profile(c.fit(None, INF, c.lam), c.t) if good.any() else None
        edges = [c.wells(j, P[j]) if good[j] else np.linspace(0, 1, 11) for j in range(s.n)]
        s.plans.append((s.p.c, c.q, round(float(np.median(c.skill)), 2), int(good.sum()), round(float(np.mean([len(e) - 1 for e in edges])), 1)))
        if all(len(a) == len(b) and np.allclose(a, b) for a, b in zip(edges, s.edges)):
            c.planes(edges)  # the grid of the splines may have changed
            return
        keep = [] if not s.F else [(s.F[i], s.X[i], s.GR[i], s.Z[i].tobytes() in s.rel) for i in np.argsort(s.F, kind="stable") if i == np.argmin(s.F) or not s.held(i)]
        c.planes(edges)
        if not keep:
            return
        s.Z, s.F, s.X, s.GR, s.rel = [], [], [], [], set()
        for y, v, g, free in keep:
            z = c.region(v)[0]
            s.add(z, [y, v, g])
            if free:
                s.rel.add(z.tobytes())

    def anneal(s, P, known, chains=100, sweeps=40):
        """The region of the domain, not solved yet, and the point of least sum of functions P.

        Along a direction the sum has one variable and the domain is a segment, so that Gibbs'
        sampling is exact; the temperature decreases from the spread of a function to 1 % of it. The high
        values near the corners of the domain inflate the spread, so that five cold sweeps end it:
        without them the point can be far above the least one (PROTOCOL3.md, section 12).
        """
        p, c, n, rng, t0 = s.p, s.cuts, s.n, s.rng, time.time()
        step = max(1, c.G // 480)
        # a point of the finer grid stands for the best of its neighbours
        G = c.G // step
        k = P[:, : G * step].reshape(n, G, step).argmin(2) + np.arange(G) * step
        t, E = c.t[k], np.take_along_axis(P, k, 1)
        x = rng.uniform(p.lo, p.hi, (chains, n))
        V, D, scale = p.V(x), p.W * p.width[:, None], np.median(E.std(1)) + 1e-300
        rows, pool = np.arange(chains), {}
        for T in scale * np.r_[np.geomspace(1, 0.01, sweeps), np.full(5, 1e-9)]:
            for j in rng.permutation(n):
                with np.errstate(divide="ignore", invalid="ignore"):
                    a, b = (p.lo - x) / D[j], (p.hi - x) / D[j]
                a, b = np.where(D[j] == 0, -INF, a), np.where(D[j] == 0, INF, b)
                low, up = np.minimum(a, b).max(1) + V[:, j], np.maximum(a, b).min(1) + V[:, j]
                e = rng.gumbel(size=(chains, G)) - E[j] / T
                e[(t[j] < low[:, None]) | (t[j] > up[:, None])] = -INF
                i = e.argmax(1)
                d = np.where(np.isfinite(e[rows, i]), t[j][i] - V[:, j], 0)
                x += d[:, None] * D[j]
                V[:, j] += d
            f = P[np.arange(n), np.minimum((V.clip(0, 1) * c.G).astype(int), c.G - 1)].sum(1)
            for y, z, v in zip(f, c.region(V), V):
                q = z.tobytes()
                if q not in known and y < pool.get(q, (INF,))[0]:
                    pool[q] = y, z, v.copy()
        s.log.append((0, time.time() - t0))
        if not pool:
            return None, None
        y, z, v = min(pool.values(), key=lambda q: q[0])
        return z, v

    def shaped(s, h, known, v0):
        """As ``master``, where the cost of an interval is the convex envelope of its profile.

        The region is chosen for the best point of the domain in it, returned too.
        """
        n, c, p = s.n, s.cuts, s.p
        P = c.profile(c.fit(None, h, c.lam), c.t)
        if s.gibbs:
            return s.anneal(P, known)
        H = [c.hulls(P[j], j) for j in range(n)]
        js = np.repeat(np.arange(n), c.m)
        ks = np.concatenate([np.arange(k) for k in c.m])
        N, L = len(js), max(len(q) for a in H for q in a)
        unit = np.median(np.ptp(P, axis=1)) + 1e-300
        a = np.concatenate([e[:-1] for e in s.edges]); b = np.concatenate([e[1:] for e in s.edges])
        pos = np.full((n, c.M), -1)
        pos[js, ks] = np.arange(N)
        eye = csr_matrix((np.ones(N), (np.arange(N), np.arange(N))), (N, N))
        one = csr_matrix((np.ones(N), (js, np.arange(N))), (n, N))
        M = p.W / p.width[:, None] * (p.hi - p.lo)
        off = p.V(np.full(n, p.lo))
        E = np.array([np.frombuffer(q, dtype=int) for q in known])
        J = np.arange(n)
        E = E.reshape(-1, n)
        G = csr_matrix((np.ones(E.size), (np.repeat(np.arange(len(E)), n), pos[J, E].ravel())), (len(E), N)) if len(E) else None
        rows = [[one, None, None, None], [-eye.multiply(a[:, None]), eye, None, None], [eye.multiply(b[:, None]), -eye, None, None], [None, one, csr_matrix(-M), None], *([[G, None, None, None]] if len(E) else [])]
        for l in range(L):
            pick = [H[j][k][min(l, len(H[j][k]) - 1)] for j, k in zip(js, ks)]
            g, q = np.array(pick).T / unit
            rows.append([csr_matrix((q, (js, np.arange(N))), (n, N)), csr_matrix((g, (js, np.arange(N))), (n, N)), None, csr_matrix(-np.eye(n))])
        Mat = bmat(rows).tocsr()
        low = np.r_[np.ones(n), np.zeros(2 * N), off, np.full(len(E) + L * n, -INF)]
        up = np.r_[np.ones(n), np.full(2 * N, INF), off, np.full(len(E), n - 1.0), np.zeros(L * n)]
        t = time.time()
        r = milp(np.r_[np.zeros(2 * N + n), np.ones(n)], integrality=np.r_[np.ones(N), np.zeros(N + 2 * n)], bounds=Bounds(np.r_[np.zeros(2 * N + n), np.full(n, -INF)], np.r_[np.ones(2 * N + n), np.full(n, INF)]), constraints=LinearConstraint(Mat, low, up), options=dict(time_limit=s.limit, mip_rel_gap=1e-3))
        s.log.append((r.status, time.time() - t))
        V = s.sample(4000)
        k, w = c.at(V)
        S, val = c.region(V), P[J, np.minimum((V.clip(0, 1) * c.G).astype(int), c.G - 1)].sum(1)
        z = None
        if r.x is not None:
            z = np.zeros(n, int)
            on = r.x[:N] > 0.5
            z[js[on]] = ks[on]
            v = r.x[N : 2 * N][on][np.argsort(js[on])]
            if z.tobytes() in known:
                z = None
        if z is None or val.min() < r.fun * unit - 1e-9:
            i = next((i for i in np.argsort(val) if S[i].tobytes() not in known), None)
            if i is not None and (z is None or val[i] < r.fun * unit):
                z, v = S[i], V[i]
        return (None, None) if z is None else (z, v)

    def local(s, vc, R, T, A, b, order, exc):
        """The search of ``algorithm.Search.step`` by changes of one variable, without domain."""
        n, m = s.n, s.cuts.M
        J = np.arange(n)
        pick, pv = None, INF
        for z in [A[b], T[0].argmin(1), *A[order[1:3]]]:
            z = z.copy()
            for _ in range(3 * n):
                base = vc + R[:, J, z].sum(1)
                V = (base[:, None, None] + R - R[:, J, z][:, :, None]).max(0)
                o = np.argsort(V, None)
                if base.max() < pv and z.tobytes() not in exc:
                    pick, pv = z.copy(), base.max()
                for i in o[:200]:
                    j, k = divmod(int(i), m)
                    w = z.copy()
                    w[j] = k
                    if V[j, k] < INF and w.tobytes() not in exc:
                        if V[j, k] < pv:
                            pick, pv = w, V[j, k]
                        break
                j, k = divmod(int(o[0]), m)
                if V[j, k] >= base.max() - 1e-12:
                    break
                z[j] = k
        return pick

    def step(s):
        """Release the bounds, or solve the region of the profiles, or a batch chosen by the master."""
        n, J, c = s.n, np.arange(s.n), s.cuts
        if s.adapt and len(c.XG) >= 1.5 * s.planned:
            s.plan()
        if not s.go and s.due():
            return
        A, y, U = np.array(s.Z), np.array(s.F), np.array(s.X)
        b, best = int(y.argmin()), s.p.best
        exc, batch, order = {z.tobytes() for z in A}, [], np.argsort(y, kind="stable")[:40]
        hh = sorted(SMOOTHERS, key=lambda h: np.median(s.err[h][-20:]) if s.err[h] else 0)
        c.Z, c.F = A, y
        rest = hh[1 + s.turn % 3]
        s.turn += 1
        Ts = {}
        slots = list(zip((hh[0], ("cv", 1, 0), ("cv", 2, 0), rest), REPAIR))
        if s.shape and s.planned and (c.skill >= 0.5).any():
            # where the profiles predict they choose alone: the regions of the other cuts take most of
            # the calls and do not improve the best point (PROTOCOL3.md, section 13)
            slots = [(SMOOTHERS[0], 0)]
        for h, repair in slots:
            if h not in Ts:
                T, W = c.tables(U[order], h)
                far = (A[:, None] != A[order][None]).sum(2)
                pred = y[order][None] + np.array([T[:, J, a].sum(1) for a in A])
                Ts[h] = T, W, np.where(far > 0, (pred - y[:, None]) / np.maximum(far, 1), 0).max(0).clip(0)
            T, W, q = Ts[h]
            q, vc = q * repair, y[order]
            R = T - q[:, None, None]
            for k in range(len(order)):
                R[k, J, A[order[k]]] += q[k]
            if s.shape and s.planned and h[0] == INF and not q.any() and (c.skill >= 0.5).any():
                pick, start = s.shaped(h[0], exc, None)
                if pick is not None:
                    batch.append((pick, start, h))
                    exc.add(pick.tobytes())
                continue
            pick = s.master(vc, R, exc) if s.p.turned else s.local(vc, R, T, A, b, order, exc)
            if pick is None:
                continue
            k = int(np.argmax(vc + R[:, J, pick].sum(1)))
            start = None if W is None else W[k, J, pick]
            batch.append((pick, start, h))
            exc.add(pick.tobytes())
        if not batch:
            if not s.finish:
                raise Stop
            s.explore()
            return
        for h in SMOOTHERS:
            if h not in Ts:
                Ts[h] = c.tables(U[order[:1]], h)
        for z, start, h in batch:
            inc = min(s.F)
            value = s.box(z, start)
            for g in SMOOTHERS:
                s.err[g].append(abs(y[order[0]] + Ts[g][0][0, J, z].sum() - value))
        s.go = s.p.best < best - 1e-6 * abs(best)
        s.won[1] += s.p.best < best - 1e-9 * abs(best)

    def unsolved(s, draws=20000):
        """A region not solved yet, drawn at random, or None if the draws find none."""
        for _ in range(draws):
            z = s.cuts.region(s.sample(1))[0] if s.p.turned else s.rng.integers(0, s.cuts.m)
            if not any((z == q).all() for q in s.Z):
                return z
        return None

    def explore(s):
        """Solve a new region or, if all are solved, descend from a random point of the domain.

        Both spend calls, so that a run ends even when the planes leave few regions.
        """
        z = s.unsolved()
        if z is not None:
            s.box(z)
            return
        b = s.descend(s.sample(1)[0])
        s.add(s.cuts.region(b[1])[0], list(b))

    def profile(s):
        """No region nor cut: descents from the least point of the profiles, fitted again each time."""
        while True:
            if len(s.cuts.XG) >= 1.5 * s.planned:
                s.plan()
            v = None
            if (s.cuts.skill >= 0.5).any():
                v = s.shaped(INF, {z.tobytes() for z in s.Z}, None)[1]
            b = s.descend(s.sample(1)[0] if v is None else v)
            for q in (b[1], v):
                if q is not None:
                    s.add(s.cuts.region(q)[0], list(b))

    def coordinate(s, x, m=20):
        """``coordinate.search`` along the directions, each line cut by the domain.

        The samples are as far apart as ``m`` of them along a side of the domain.
        """
        p, n, rng = s.p, s.n, s.rng
        step, idle, f = (p.hi - p.lo) / m, 0, p.f(x)
        while True:
            before = f
            for j in rng.permutation(n):
                d = p.W[j]
                with np.errstate(divide="ignore", invalid="ignore"):
                    a, b = (p.lo - x) / d, (p.hi - x) / d
                free = abs(d) > 1e-12
                low, up = np.minimum(a, b)[free].max(), np.maximum(a, b)[free].min()
                line = lambda t: p.f(np.clip(x + t * d, p.lo, p.hi))
                count = max(2, int(round((up - low) / step)))
                T = low + (up - low) * (np.arange(count) + rng.uniform()) / count
                t = T[int(np.argmin([line(q) for q in T]))]
                h = (up - low) / count
                r = minimize_scalar(line, bounds=(max(low, t - h), min(up, t + h)), method="bounded", options={"maxiter": 10})
                if r.fun < f:
                    x, f = np.clip(x + r.x * d, p.lo, p.hi), r.fun
            b = s.descend(p.V(x))
            if b[0] < f:
                f, x = b[0], np.clip(p.X(b[1]), p.lo, p.hi)
            idle = 0 if f < before - 1e-9 * max(1, abs(before)) else idle + 1
            if idle == 2:
                x, idle = rng.uniform(p.lo, p.hi, n), 0
                f = p.f(x)

    def other(s, pilot):
        """Another pilot: one value per region, and the same descents (``pilots.Boxes``)."""
        k, gp = 0, sm.Surrogate("gp", s.n, s.cuts.M)
        while True:
            reference = s.p.best
            for _ in range(4):
                z = None
                if pilot == "gpseq":
                    Z, f = np.array(s.Z), np.array(s.F)
                    gp.fit(Z, f, k % 4 == 0)
                    z = gp_master(s, gp, float(k % 4), {q.tobytes() for q in Z}, list(Z[np.argsort(f, kind="stable")[:3]]))
                s.explore() if z is None else s.box(z)
                k += 1
            s.won[1] += s.p.best < reference - 1e-9 * abs(reference)
            if s.p.best >= reference - 1e-6 * abs(reference):
                while s.due():
                    pass


def gp_master(s, gp, kappa, known, start):
    """``surrogate_master.cuts_master`` with the constraints of the domain."""
    n, c, p = s.n, s.cuts, s.p
    m, J = c.M, np.arange(n)
    pts, vals, centers, best = [], [], [], [None, INF]

    def add(z):
        C = np.concatenate([z[None], sm.neighbours(z, m, 1)])
        C = C[(C < c.m).all(1)]
        q = (gp.predict(C, kappa) - gp.mean) / gp.std
        d = np.zeros((n, m))
        j = (C[1:] != z).argmax(1)
        d[j, C[1:][np.arange(len(j)), j]] = q[1:] - q[0]
        centers.append((z, q[0], d)); pts.append(C); vals.append(q)
        for i in np.argsort(q, kind="stable"):
            if q[i] >= best[1]:
                break
            if C[i].tobytes() not in known and (not p.turned or p.place((s.sides(C[i])[0] + s.sides(C[i])[1]) / 2, *s.sides(C[i])) is not None):
                best[:] = C[i], q[i]
                break

    for z in start:
        add(z)
    if not p.turned and (c.m == m).all():
        return sm.cuts_master(gp, kappa, known, start)[0]
    seen = {z.tobytes() for z in start}
    for _ in range(5):
        K, q = np.concatenate(pts), np.concatenate(vals)
        R, v = [], []
        for z, v0, d in centers:
            h = (K != z).sum(1)
            far = h > 0
            e = max(0.0, ((v0 + d[J, K].sum(1) - q)[far] / h[far]).max())
            r = d - e
            r[J, z] += e
            R.append(r); v.append(v0)
        z = s.master(np.array(v), np.array(R), known, node_limit=50, mip_rel_gap=0.02)
        if z is None or z.tobytes() in seen:
            break
        seen.add(z.tobytes())
        add(z)
    return best[0]


def even(n, m):
    return [np.linspace(0, 1, m + 1)] * n


def run(pilot, p, seed, edges, probe=False, ends=(), **options):
    """Spend the budget along the directions of the problem."""
    s = Search(p, edges, seed=seed, **options)
    with suppress(Stop):
        x = p.lo + (p.hi - p.lo) * np.random.default_rng(seed).uniform(size=p.n)
        if pilot == "coordinate":
            s.coordinate(x)
        if probe:
            s.probe()
        good = s.planned and (s.cuts.skill >= 0.5).any()
        s.known(ends)
        if good and not s.F:  # the profiles choose the first region
            if pilot == "profile":
                s.profile()
            s.box(*s.shaped(INF, [], None))
        elif not good:
            s.design(x)
        while pilot == "fitted":
            s.step()
        if pilot == "profile":
            s.profile()
        s.other(pilot)
    return s

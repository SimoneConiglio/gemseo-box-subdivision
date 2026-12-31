from __future__ import annotations

import sys
import time
import warnings
from contextlib import suppress

import numpy as np
from benchmarks import surrogate_master as sm
from scipy.optimize import minimize

warnings.filterwarnings("ignore")


class Stop(BaseException): pass


class Enough(Exception): pass


class Problem:
    """Objective over the unit cube; a value and a gradient cost one call each."""
    def __init__(self, name, n, budget):
        from benchmarks.problems import PROBLEMS
        self.p = PROBLEMS[name]; self.n = n; self.L = self.p.lower_bound; self.W = self.p.upper_bound - self.L
        self.limit = self.budget = budget; self.c = 0; self.best = np.inf; self.x = None; self.h = []

    def f(self, u):
        if self.c >= self.limit: raise Stop
        self.c += 1; v = float(self.p.objective(self.L + self.W * u))
        if v < self.best: self.best, self.x = v, u.copy(); self.h.append((self.c, v))
        return v

    def g(self, u):
        if self.c >= self.limit: raise Stop
        self.c += 1; return self.W * np.asarray(self.p.gradient(self.L + self.W * u), float).ravel()


class Phi:
    """Increasing transformation (exp(a z)-1)/a of the scaled objective, linear beyond |z|=3."""
    def __init__(self, a=0., mu=0., sd=1.): self.a, self.mu, self.sd = a, mu, sd

    def __call__(self, y):
        z = (np.asarray(y, float) - self.mu) / self.sd
        if not self.a: return z
        c = z.clip(-3, 3); return np.expm1(self.a * c) / self.a + np.exp(self.a * c) * (z - c)

    def slope(self, y):
        z = (np.asarray(y, float) - self.mu) / self.sd; return np.exp(self.a * z.clip(-3, 3)) / self.sd

    def inverse(self, p):
        if self.a:
            lo, hi = np.expm1(-3 * self.a) / self.a, np.expm1(3 * self.a) / self.a; c = np.clip(p, lo, hi)
            z = np.log1p(self.a * c) / self.a; p = z + (p - c) * np.exp(-self.a * z)
        return self.mu + self.sd * p


class Cuts:
    """Cuts linear in the one-hot vector, fitted to every value and gradient computed.

    Each variable has a cubic spline; its coefficients minimize the weighted squared
    errors on the values and on the gradients, plus a penalty on the second differences.
    A finite bandwidth weights the points by their distance to the centre of the cut.
    """
    def __init__(self, n, m, knots=6, cells=20):
        from scipy.interpolate import BSpline
        self.n, self.m, self.q = n, m, m * knots; q = self.q; self.N = q + 3; self.G = m * cells
        kn = np.arange(-3, q + 4) / q; e = np.eye(self.N); self.B = BSpline(kn, e, 3); self.dB = self.B.derivative()
        self.X = []; self.y = []; self.XG = []; self.D = []; self.yg = []; self.phi = Phi(); D = np.diff(np.eye(self.N), 2, axis=0); self.P = D.T @ D
        tt = (np.arange(self.G) + .5) / self.G; self.BT = self.B(tt); self.t = tt
        self.V = np.zeros((0, n * self.N)); self.DD = np.zeros((0, n, self.N)); self.cache = {}

    def add(self, x, d):
        k = next((k for k in range(len(self.X) - 1, -1, -1) if (self.X[k] == x).all()), None)
        self.yg.append(self.y[k] if k is not None else np.median(self.y)); self.XG.append(x.copy()); self.D.append(d)

    def value(self, x, v): self.X.append(x.copy()); self.y.append(v)

    def sync(self):
        k = len(self.V)
        if k < len(self.X):
            X = np.array(self.X[k:]); self.V = np.vstack([self.V, self.B(X).reshape(len(X), -1)])
        k = len(self.DD)
        if k < len(self.XG):
            self.DD = np.concatenate([self.DD, self.dB(np.array(self.XG[k:])) / self.m])

    def fit(self, c, h, lam, wd=1.0):
        """Coefficients (n, N) of the cut centred at c."""
        self.sync(); X = np.array(self.X); y = self.phi(self.y); XG = np.array(self.XG); D = np.array(self.D) * self.phi.slope(self.yg)[:, None] / self.m; n, N = self.n, self.N
        sp = np.median(y) - y.min() + 1e-12; down = 1 / (1 + ((y - np.median(y)).clip(0) / (3 * sp))**2); sc = max(np.minimum(y, np.median(y) + 3 * sp).std(), 1e-12)
        if np.isinf(h): wv = np.ones(len(X)); wg = np.ones(len(XG))
        else:
            d = ((X - c)**2).mean(1); g = ((XG - c)**2).mean(1); d0 = min(d.min(), g.min())
            wv = np.exp(-(d - d0) / 2 / h / h) + 1e-6; wg = np.exp(-(g - d0) / 2 / h / h) + 1e-6
        wv = wv * down; mu = wv @ y / wv.sum(); r = (y - mu) / sc; V = self.V - (wv @ self.V) / wv.sum()
        M = (V * wv[:, None]).T @ V; rhs = V.T @ (wv * r)
        for j in range(n):
            a = slice(j * N, (j + 1) * N); Q = self.DD[:, j]; M[a, a] += wd * (Q * wg[:, None]).T @ Q + lam * self.P + 1e-4 * np.eye(N)
            rhs[a] += wd * Q.T @ (wg * D[:, j] / sc)
        from scipy.linalg import cho_factor
        from scipy.linalg import cho_solve
        return sc * cho_solve(cho_factor(M, check_finite=False), rhs, check_finite=False).reshape(n, N)

    def transform(self, Z, F, grid):
        """The transformation of least leave-one-out error, measured on the objective itself."""
        cap = np.median(F) + 2 * (np.median(F) - F.min() + 1e-12); y = np.minimum(F, cap); mu, sd = np.median(y), y.std() + 1e-12; best = (np.inf, Phi(0., mu, sd)); self.Z = Z
        for a in grid:
            p = Phi(a, mu, sd); self.F = p(y); self.crossval(None); v = np.abs(np.minimum(p.inverse(self.loo), cap) - y).mean()
            if v < .97 * best[0]: best = (v, p)
        self.phi = best[1]

    def crossval(self, C, kappa=0):
        """As boxes, with the penalty of least leave-one-out error, in closed form."""
        n, m = self.n, self.m; J = np.arange(n); A = np.eye(m)[self.Z].reshape(len(self.Z), -1); y = self.F
        y = np.minimum(y, np.median(y) + 2 * (np.median(y) - y.min() + 1e-12)); r = y - y.mean(); V = A - A.mean(0); N = len(y); best = (np.inf, None)
        g = np.arange(m) - (m - 1) / 2
        g = g / abs(g).max(); d = abs(g[:, None] - g[None]); lin = np.outer(g, g); q2 = np.outer(g * g, g * g)

        def sm(l):
            return (1 + 5**.5 * d / l + 5 * d * d / 3 / l / l) * np.exp(-5**.5 * d / l)
        for K0 in (lin + q2, lin + q2 + .1 * sm(1.), lin + q2 + sm(.6), .1 * (lin + q2) + sm(.25)):
            VK = np.einsum("ijk,kl->ijl", V.reshape(N, n, m), K0).reshape(N, -1); G = VK @ V.T; e, Q = np.linalg.eigh(G); e = e.clip(0); q = Q.T @ r
            for lam in 10.**np.arange(-2, 3.1, .5):
                a = Q @ (q / (e + lam)); d = (Q * Q) @ (1 / (e + lam)); loo = ((a / d)**2).mean()
                if loo < best[0]: best = (loo, VK.T @ a, r @ a / N, VK, Q, e + lam, K0, a / d)
        self.loo = y - best[7]; w = best[1].reshape(n, m)
        if C is None: return None
        if kappa:
            # the coefficients are lowered by their own standard deviation
            _, _, v2, VK, Q, ev, K0, _ = best; H = (Q.T @ VK) / np.sqrt(ev)[:, None]
            w = w - kappa * np.sqrt((v2 * (np.tile(np.diag(K0), n) - (H * H).sum(0))).clip(0)).reshape(n, m)
        I = np.minimum((C * m).astype(int), m - 1); T = w[None] - w[J, I][:, :, None]
        return T, np.full(T.shape, self.G // m // 2)

    def boxes(self, C, lam, wd=0):
        """Least squares on the values of the boxes only, one coefficient per interval."""
        n, m = self.n, self.m; Z, y = self.Z, self.F; J = np.arange(n); A = np.eye(m)[Z].reshape(len(Z), -1)
        y = np.minimum(y, np.median(y) + 3 * (np.median(y) - y.min() + 1e-12)); r = y - y.mean(); V = A - A.mean(0); M = V.T @ V
        D = np.diff(np.eye(m), 2, axis=0); D1 = np.diff(np.eye(m), 1, axis=0); D3 = np.diff(np.eye(m), 3, axis=0); P = (lam * (D.T @ D) + .1 * lam * (D1.T @ D1) if not wd else lam * (D3.T @ D3) + wd * (D1.T @ D1)) + 1e-3 * np.eye(m)
        for j in J: M[j * m:j * m + m, j * m:j * m + m] += P
        w = np.linalg.solve(M, V.T @ r).reshape(n, m); I = np.minimum((C * m).astype(int), m - 1)
        T = w[None] - w[J, I][:, :, None]
        return T, np.full(T.shape, self.G // m // 2)

    def tables(self, C, v, cfg):
        h, lam, wd = cfg; n = self.n; K = len(C)
        if h == "box": return self.boxes(C, lam, wd)
        if h == "cv": return self.crossval(C, lam)
        if np.isinf(h): co = [self.fit(None, h, lam, wd)] * K
        else:
            co = [self.fit(c, h, lam, wd) for c in C[:3]]
            co = [co[k] if k < 3 else co[int(((C[:3] - C[k])**2).sum(1).argmin())] for k in range(K)]
        T = []; W = []
        for k in range(K):
            P = P0 if k and co[k] is co[k - 1] else co[k] @ self.BT.T
            at = np.einsum("jb,jb->j", self.B(C[k]), co[k])
            Q = (P - at[:, None]).reshape(n, self.m, -1); T.append(Q.min(2)); W.append(Q.argmin(2))
        return np.array(T), np.array(W)


I = np.inf
TRACE = None
HS3 = ((I, .1, 1.), ("box", .3, 0), ("box", 100, .01), (.05, 1e-2, 1.))
HS4 = ((I, .1, 1.), ("box", .3, 0), ("box", 100, .01), (.15, 1e-2, 1.), (.05, 1e-2, 1.))
HS7 = ((I, .1, 1.), (I, 1e-3, 1.), ("cv", 0, 0), (.15, 1e-2, 1.), (.05, 1e-2, 1.))
HS8 = ((I, .1, 1.), (I, 1e-3, 1.), (I, 1e4, 1e-3), ("cv", 0, 0), (.15, 1e-2, 1.), (.05, 1e-2, 1.))
HS5 = ((I, .1, 1.), ("cv", 0, 0), (.15, 1e-2, 1.), (.05, 1e-2, 1.))
HS6 = ((I, .1, 1.), ("cv", 0, 0), ("box", .3, 0), (.15, 1e-2, 1.), (.05, 1e-2, 1.))
HS2 = ((I, .1, 1.), ("box", .3, 0), ("box", 10, 0), (.15, 1e-2, 1.), (.05, 1e-2, 1.))
HS = ((I, .1, 1.), ("box", .3, 0), (.15, 1e-2, 1.), (.05, 1e-2, 1.))


class Window:
    """The problem restricted to a window, seen as a unit cube."""
    def __init__(self, p, lo, w): self.p, self.lo, self.w, self.n = p, lo, w, p.n
    c = property(lambda s: s.p.c); best=property(lambda s: s.p.best)

    def f(self, u): return self.p.f(self.lo + self.w * u)
    def g(self, u): return self.w * self.p.g(self.lo + self.w * u)


class Search:
    """The outer approximation on one window."""
    def __init__(self, p, data, m, covers, pts, hs, share, won0, rep, dist, seq=0, sel="err", kap=None, late=0, tr=0, phi=(), skip=0, far=0):
        self.far = far; self.gb, self.grel = [], []; self.skip = skip; self.phi = phi; self.tr, self.rad = tr, {}; self.late, self.go = late, True; self.kap = kap; self.seq, self.sel, self.got = seq, sel, {h: [] for h in hs}
        self.p, self.data, self.m, self.pts, self.hs, self.share, self.rep, self.dist, self.n = p, data, m, pts, hs, share, rep, dist, p.n
        self.cuts = Cuts(p.n, m); self.Z, self.F, self.X, self.GR = [], [], [], []; self.rel = set(); self.won = list(won0); self.spent = 0; self.err = {h: [] for h in hs}
        X, y, XG, D = data
        for x, v in zip(X, y, strict=False):
            u = (x - p.lo) / p.w
            if (u >= 0).all() and (u <= 1).all(): self.cuts.value(u, v)
        for x, d in zip(XG, D, strict=False):
            u = (x - p.lo) / p.w
            if (u >= 0).all() and (u <= 1).all(): self.cuts.add(u, d * p.w)
        self.covers = covers; self.doe = None

    def descend(self, u, lo, hi, points, w):
        p = self.p; b = [np.inf, None, None]; cnt = [0]; X, y, XG, D = self.data

        def f(z):
            x = np.clip(z * w, lo, hi)
            if points and cnt[0] >= points: raise Enough
            cnt[0] += 1; v = p.f(x); self.cuts.value(x, v); X.append(p.lo + p.w * x); y.append(v)
            if v < b[0]: b[:] = v, x, None
            return v

        def g(z):
            x = np.clip(z * w, lo, hi); d = p.g(x); self.cuts.add(x, d); XG.append(p.lo + p.w * x); D.append(d / p.w)
            if b[1] is not None and (x == b[1]).all(): b[2] = d
            return w * d
        with suppress(Enough):
            minimize(f, u / w, jac=g, method="SLSQP", bounds=list(zip(lo / w, hi / w, strict=False)), options={"maxiter": points or 1000, "ftol": 1e-9})
        return b

    def add(self, z, b):
        k = [i for i, q in enumerate(self.Z) if (q == z).all()]
        if not k: self.Z.append(z.copy()); self.F.append(b[0]); self.X.append(b[1]); self.GR.append(b[2])
        elif b[0] < self.F[k[0]]: self.F[k[0]], self.X[k[0]], self.GR[k[0]] = b
        return b[0]

    def box(self, z, start=None):
        m = self.m; lo, hi = z / m, (z + 1) / m
        return self.add(z, self.descend((lo + hi) / 2 if start is None else np.clip(start, lo, hi), lo, hi, self.pts, 1 / m))

    def design(self, u):
        for z in sm.covering_boxes(np.minimum((u * self.m).astype(int), self.m - 1), self.m, self.covers): self.box(z)

    def held(self, i):
        g, x, z, m = self.GR[i], self.X[i], self.Z[i], self.m
        if g is None: return False
        e = 1e-6; return bool((((x <= z / m + e) & (g > 0) & (z > 0)) | ((x >= (z + 1) / m - e) & (g < 0) & (z < m - 1))).any())

    def release(self, i):
        n, m = self.n, self.m; self.rel.add(self.Z[i].tobytes()); c = self.p.c; v = self.F[i]
        try: b = self.descend(self.X[i], np.zeros(n), np.ones(n), 0, 1.)
        finally: self.spent += self.p.c - c
        q = np.minimum((b[1] * m).astype(int), m - 1); self.won[0] += b[0] <= min(self.F) and b[0] < v - 1e-9 * abs(v); self.add(q, b); self.rel.add(q.tobytes())

    def away(self, U, y):
        """A descent without the bounds of the box, from the best predicted box far from the points known."""
        n, m = self.n, self.m; self.cuts.Z, self.cuts.F = np.array(self.Z), y; self.cuts.phi = Phi(); J = np.arange(n); b = int(y.argmin()); rng = np.random.default_rng(len(self.Z))
        T = self.cuts.tables(U[[b]], y[[b]], ("cv", 0, 0))[0][0]; Q = rng.integers(m, size=(2000, n)); d = np.linalg.norm((Q[:, None] + .5) / m - U[None], axis=2).min(1) if len(U) * n < 1e4 else np.array([np.linalg.norm((q + .5) / m - U, axis=1).min() for q in Q])
        ok = np.flatnonzero(d >= min(self.dist * np.sqrt(n), np.quantile(d, .5))); z = Q[ok[T[J, Q[ok]].sum(1).argmin()]]; c = self.p.c; b0 = self.p.best
        try: v = self.descend((z + .5) / m, np.zeros(n), np.ones(n), 0, 1.)
        finally: self.spent += self.p.c - c
        self.won[0] += v[0] < b0 - 1e-9 * abs(b0); q = np.minimum((v[1] * m).astype(int), m - 1); self.add(q, v); self.rel.add(q.tobytes())

    def step(self):
        """Release bounds, or solve a batch of boxes chosen by the master."""
        n, m, rep, hs, seq = self.n, self.m, self.rep, self.hs, self.seq; J = np.arange(n); y = np.array(self.F); b = int(y.argmin()); U = np.array(self.X); Z = self.Z
        # late=2: also when the last descent gained more per call than the last boxes
        first = self.late == 2 and len(self.gb) >= 1 and (not self.grel or (self.grel[-1] > 0 and self.grel[-1] >= np.mean(self.gb[-2:])))
        if self.share and (first or not (self.late and self.go)):
            C = [i for i in np.argsort(y, kind="stable") if Z[i].tobytes() not in self.rel and (i == b or self.held(i)) and (i == b or not ((y < y[i]) & (np.linalg.norm(U - U[i], axis=1) < self.dist * np.sqrt(n))).any())]
            if C and (C[0] == b or first or self.spent < self.won[0] / sum(self.won) * self.p.c):
                c0, b0 = self.p.c, self.p.best
                try: self.release(C[0])
                finally: self.grel.append((b0 - self.p.best) / max(1, self.p.c - c0))
                return
            if self.far and not C and self.p.c >= 0 and self.spent < self.won[0] / sum(self.won) * self.p.c and len(self.gb) > 1 and self.gb[-1] <= 0: self.away(U, y); return
        A = np.array(Z)
        if self.phi: self.cuts.transform(A, y, self.phi)
        else: self.cuts.phi = Phi()
        phi = self.cuts.phi; y = phi(y); exc = {z.tobytes() for z in A}; batch = []; order = np.argsort(y, kind="stable")[:40]; best = self.p.best; c1 = self.p.c
        if self.sel == "err": hh = sorted(hs, key=lambda h: np.median(self.err[h][-20:]) if self.err[h] else 0)
        else: hh = sorted(hs, key=lambda h: np.mean([(y < v).mean() for v in self.got[h][-6:]]) if self.got[h] else 0)
        Ts = {}; self.cuts.Z, self.cuts.F = A, y
        probes = len(rep)
        for q in range(probes):
            if self.kap:
                cand = [g for g in hh if g[0] != "cv" or not g[1]]
                rest = cand[-1] if len(cand) < 3 else cand[1 + getattr(self, "turn", 0) % (len(cand) - 1)] if self.kap[1] else cand[2 + getattr(self, "turn", 0) % (len(cand) - 2)]
                h = [cand[0], ("cv", self.kap[0], 0), ("cv", self.kap[1], 0) if self.kap[1] else cand[1], rest][q]
                if q == 3:
                    self.turn = getattr(self, "turn", 0) + 1
                    # a cut much less reliable than the best one is followed one time in four
                    if self.skip and self.turn % 4 and self.err[rest] and np.median(self.err[rest][-20:]) > self.skip * np.median(self.err[cand[0]][-20:]): continue
            elif seq: self.turn = getattr(self, "turn", -1) + 1; h = hh[0] if self.turn % 2 == 0 else hh[1 + (self.turn // 2) % (len(hh) - 1)]
            else: h = hh[0] if q < max(1, probes - len(hs) + 1) else hh[q - (probes - len(hs))]
            if h not in Ts:
                T, W = self.cuts.tables(U[order], y[order], h); far = (A[:, None] != A[order][None]).sum(2)
                pred = y[order][None] + np.array([T[:, J, a].sum(1) for a in A])
                Ts[h] = (T, W, np.where(far > 0, (pred - y[:, None]) / np.maximum(far, 1), 0).max(0).clip(0))
            T, W, c = Ts[h]; Zc = A[order]; vc = y[order]; c = c * rep[q]; R = T - c[:, None, None]
            for k in range(len(Zc)): R[k, J, Zc[k]] += c[k]
            pick, pv = None, np.inf; loc = self.tr and not (h[0] == "cv" and h[1])
            if loc:
                # exact for one cut: the best changes of at most rad variables of the best box
                rad = max(1, round(self.rad.setdefault(h, float(n))))
                while pick is None:
                    z = A[b].copy(); used = set()
                    for _ in range(rad):
                        base = vc + R[:, J, z].sum(1); V = (base[:, None, None] + R - R[:, J, z][:, :, None]).max(0); V[J, z] = np.inf
                        if used: V[list(used)] = np.inf
                        o = np.argsort(V, None)
                        if pick is not None and V.flat[o[0]] >= base.max() - 1e-12: break
                        for i in o[:300]:
                            j, k = divmod(int(i), m); w = z.copy(); w[j] = k
                            if w.tobytes() not in exc:
                                if V[j, k] < pv: pick, pv = w, V[j, k]
                                break
                        j, k = divmod(int(o[0]), m); z[j] = k; used.add(j)
                    # every box within the radius is known: the radius grows
                    if pick is None:
                        if rad >= n: break
                        rad = min(n, 2 * rad); self.rad[h] = float(rad)
            for z in [] if loc else [A[b], T[0].argmin(1), *A[order[1:3]]]:
                z = z.copy()
                for _ in range(3 * n):
                    base = vc + R[:, J, z].sum(1); V = (base[:, None, None] + R - R[:, J, z][:, :, None]).max(0); o = np.argsort(V, None)
                    if base.max() < pv and z.tobytes() not in exc: pick, pv = z.copy(), base.max()
                    for i in o[:200]:
                        j, k = divmod(int(i), m); w = z.copy(); w[j] = k
                        if w.tobytes() not in exc:
                            if V[j, k] < pv: pick, pv = w, V[j, k]
                            break
                    j, k = divmod(int(o[0]), m)
                    if V[j, k] >= base.max() - 1e-12: break
                    z[j] = k
            if pick is None: continue
            pick = np.asarray(pick, int); k = int(np.argmax(vc + R[:, J, pick].sum(1))); st = (pick * self.cuts.G // m + W[k, J, pick] + .5) / self.cuts.G
            batch.append((pick, st, {g: (y[order] + Ts[g][0][:, J, pick].sum(1))[0] for g in Ts}, h)); exc.add(pick.tobytes())
        if seq or self.kap:
            for h in hs:
                if h not in Ts: Ts[h] = (self.cuts.tables(U[order[:1]], y[order[:1]], h)[0],)
            batch = [(z, st, {g: y[order[0]] + Ts[g][0][0, J, z].sum() for g in Ts}, h) for z, st, _, h in batch]
        if not batch: raise Stop
        for z, st, preds, h in batch:
            preds = {g: float(phi.inverse(v)) for g, v in preds.items()}; inc = min(self.F); H = int((z != self.Z[int(np.argmin(self.F))]).sum()); v = self.box(z, st)
            if self.tr and h in self.rad: self.rad[h] = min(n, max(H, self.rad[h]) * 2) if v < inc - 1e-6 * abs(inc) else max(1., min(H, self.rad[h]) / 2) if self.rad[h] > 1 else (n if self.tr == 2 else 1.)
            TRACE and TRACE.append((h, round(float(preds[h]), 2))); self.got.setdefault(h, []).append(v)
            for g in self.hs:
                if g in preds: self.err[g].append(abs(preds[g] - v))
        self.gb.append((best - self.p.best) / max(1, self.p.c - c1)); self.go = self.p.best < best - 1e-6 * abs(best); self.won[1] += self.p.best < best - 1e-9 * abs(best)


def run(p, seed, m=10, covers=2, pts=10, hs=HS, reserve=10, share=.5, won0=(1, 4), rep=(0, 0, .3, 1), dist=.25, zoom=.2, pat=4, zcov=1, zshare=.4, zpat=3, seq=0, sel="err", kap=None, late=0, tr=0, phi=(), skip=0, far=0, zfrom=0, verbose=0):
    n = p.n; p.limit = p.budget - reserve * n; data = ([], [], [], []); kw = {"m": m, "pts": pts, "hs": hs, "share": share, "won0": won0, "rep": rep, "dist": dist, "seq": seq, "sel": sel, "kap": kap, "late": late, "tr": tr, "phi": phi, "skip": skip, "far": far}; nw = 0; deep = False
    root = Search(Window(p, np.zeros(n), 1.), data, covers=covers, **kw)

    def until_stall(s, k):
        q = 0; start = p.best
        while q < k:
            b = p.best; s.step(); q = 0 if p.best < b - 1e-6 * abs(b) else q + 1
        return p.best < start - 1e-6 * abs(start)
    try:
        root.design(np.random.default_rng(seed).uniform(size=n))
        inside = 0; w = zoom; seen = None
        while True:
            until_stall(root, pat)
            # the windows get at most a share of the budget, and only around a new best point
            while zoom and p.c >= zfrom * p.limit and inside < zshare * p.c and (seen is None or p.best < seen - 1e-6 * abs(seen) or w > zoom**2 * 1.01):
                if seen is not None and p.best < seen - 1e-6 * abs(seen) and not deep: w = zoom
                c0 = p.c; nw += 1; lo = np.clip(p.x - w / 2, 0, 1 - w); b0 = p.best; seen = b0
                s = Search(Window(p, lo, w), data, covers=zcov, **kw)
                try: s.design((p.x - lo) / w); until_stall(s, zpat)
                finally: inside += p.c - c0
                deep = p.best < b0 - 1e-6 * abs(b0)
                if verbose: print("window", round(w, 3), c0, p.c, round(b0, 3), round(p.best, 3))
                if not deep: w = w * zoom if w > zoom**2 * 1.01 else zoom
                if not deep and w == zoom: break
    except Stop: pass
    p.limit = p.budget; before = p.best
    with suppress(Stop): root.descend(p.x, np.zeros(n), np.ones(n), 0, 1.)
    if verbose: print("a", root.cuts.phi.a, "boxes", len(root.Z), "released", len(root.rel), "spent", root.spent, {h: len(v) for h, v in root.got.items()}, {h: float(np.median(e)) for h, e in root.err.items() if e})
    return {"best": p.best, "boxes": len(root.Z), "rel": nw, "cost": p.c, "before": before, "h": p.h}


if __name__ == "__main__":
    name, n, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); t = time.time(); p = Problem(name, n, 2500)
    kw = eval(f"dict({sys.argv[4]})") if len(sys.argv) > 4 else {}
    r = run(p, seed, **kw); o = None
    with suppress(Exception): o = float(p.p.optimum(n))
    s = next((c for c, v in r["h"] if o is not None and v - o <= 1e-4 * max(1, abs(o))), None)
    print(f"{name:24s} {n} {seed} best {r['best']:.5g} opt {o} solved_at {s} boxes {r['boxes']} rel {r['rel']} t {time.time() - t:.0f}", flush=True)

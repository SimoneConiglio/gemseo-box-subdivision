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
"""Prototype: the master minimizes a surrogate of the values of the boxes.

The surrogate interpolates the values of the sub-problems solved, over the
indices of the intervals, and is minimized over the boxes not yet solved.

Modes: ``random`` (random box in the trust region), ``two`` (the configuration of
the paper, two intervals), or ``<model>_<region>_<kappa>``
with model among ``quad`` (full quadratic in the interval indices), ``add`` (one
free smooth function per variable, linear in the one-hot variables), ``gp``
(``add`` and a product kernel), ``cat`` (as ``gp`` with unordered intervals),
region ``tr`` (trust region of the probe), ``wide`` (as ``cut``, a quarter of the
variables at most changed from the best box), ``mix`` (``tr`` and ``cut`` for every
other probe), ``all`` (local search over every box),
``cut`` (outer approximation of the surrogate, repaired cuts and a mixed-integer
program), ``oa`` (tangent cuts of ``add``, too slow) or ``sep`` (one linear cut of
``add``), and kappa the largest
weight of the standard deviation, spread over the probes. A fourth field is the
number of covers of the initial boxes, each visiting every interval once, instead
of the four random boxes of the master; with the suffix ``r``, the covers are drawn
at random. No random number otherwise.

Usage:
    python -m benchmarks.surrogate_master <mode> <problem> <dimension> <seed>
    python -m benchmarks.surrogate_master all <out.jsonl> <modes> <dimension> <problems> <seeds>
"""

# ruff: noqa
import json
import os
import sys
import time
from contextlib import nullcontext

import numpy as np
from scipy.linalg import cho_factor, cho_solve, cholesky, solve_triangular
from scipy.optimize import minimize

from gemseo_bilevel_outer_approximation.algos.opt.core import (
    outer_approximation_optimizer as core,
)


class Surrogate:
    """A Gaussian process over the interval indices, fitted by likelihood."""

    def __init__(self, model, n, m):
        self.model, self.n, self.m, self.theta = model, n, m, None
        self.grid = np.linspace(-1, 1, m)
        d = np.abs(self.grid[:, None] - self.grid[None])
        self.dist = d if model != "cat" else 1.0 - np.eye(m)

    def table(self, log_length):
        r = np.sqrt(5) * self.dist / np.exp(log_length)
        return (1 + r + r * r / 3) * np.exp(-r)

    # theta: log variances (linear, quadratic/additive, product), lengths, noise
    def kernel(self, t, A, B):
        g = self.grid
        n = self.n
        dot = g[A] @ g[B].T
        K = np.exp(t[0]) * (1 + dot / n)
        if self.model == "quad":
            return (
                K
                + np.exp(t[1]) * ((g[A] ** 2) @ (g[B] ** 2).T / n)
                + np.exp(t[2]) * (dot / n) ** 2
            )
        T = self.table(t[3])
        K = (
            K
            + np.exp(t[1])
            * sum(T[A[:, j][:, None], B[:, j][None]] for j in range(n))
            / n
        )
        if self.model != "cat":
            K = K + np.exp(t[5]) * ((g[A] ** 2) @ (g[B] ** 2).T / n)
        if self.model in ("gp", "cat"):
            r2 = (
                sum(self.dist[A[:, j][:, None], B[:, j][None]] ** 2 for j in range(n))
                / n
            )
            r = np.sqrt(5 * r2) / np.exp(t[4])
            K = K + np.exp(t[2]) * (1 + r + r * r / 3) * np.exp(-r)
        return K

    def diag(self, t, A):
        g2 = self.grid[A] ** 2
        s = g2.sum(1) / self.n
        q = (g2**2).sum(1) / self.n
        d = np.exp(t[0]) * (1 + s)
        if self.model == "quad":
            return d + np.exp(t[1]) * q + np.exp(t[2]) * s**2
        d = d + np.exp(t[1])
        if self.model != "cat":
            d = d + np.exp(t[5]) * q
        if self.model in ("gp", "cat"):
            d = d + np.exp(t[2])
        return d

    def fit(self, Z, y, optimize):
        self.Z = Z
        # The values far above the median carry no information on the minimum.
        lo, med = y.min(), np.median(y)
        cap = med + 2 * max(med - lo, 1e-12)
        y = np.minimum(y, cap)
        self.mean, self.std = y.mean(), max(y.std(), 1e-12)
        v = (y - self.mean) / self.std
        bounds = [(-6, 6)] * 3 + [(-2.5, 2), (-2.5, 2), (-6, 6), (-9, 0)]
        prior = np.array([-1, 0, -1, -0.5, -0.5, -1, -4.0])

        def nll(t):
            K = self.kernel(t, Z, Z)
            K[np.diag_indices_from(K)] += np.exp(t[6]) + 1e-8
            try:
                L = cholesky(K, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                return 1e10
            a = solve_triangular(L, v, lower=True, check_finite=False)
            return (
                0.5 * a @ a
                + np.log(np.diag(L)).sum()
                + 0.5 * (((t - prior) / 3) ** 2).sum()
            )

        if self.theta is None or optimize:
            start = prior if self.theta is None else self.theta
            self.theta = minimize(
                nll, start, method="L-BFGS-B", bounds=bounds, options={"maxiter": 15}
            ).x
        t = self.theta
        K = self.kernel(t, Z, Z)
        K[np.diag_indices_from(K)] += np.exp(t[6]) + 1e-8
        self.cho = cho_factor(K, lower=True, check_finite=False)
        self.weights = cho_solve(self.cho, v)

    def predict(self, A, kappa):
        k = self.kernel(self.theta, A, self.Z)
        mu = k @ self.weights
        if kappa:
            w = solve_triangular(self.cho[0], k.T, lower=True, check_finite=False)
            mu = mu - kappa * np.sqrt(
                np.maximum(self.diag(self.theta, A) - (w * w).sum(0), 0)
            )
        return self.mean + self.std * mu


def outer_approximation(s, kappa, excluded, start, max_cuts=60, tol=1e-3):
    r"""Minimize the lower confidence bound of an additive surrogate by cuts.

    Over the one-hot vector $a$, the covariances with the boxes solved are linear,
    $k(a) = F a$, and so is the prior variance, $c^T a$. The prediction is then
    linear and $\sigma(a) = \sqrt{c^T a - a^T F^T K^{-1} F a}$ is concave, so that
    the bound is convex: its tangents are valid cuts, without convexification.

    Returns:
        The box, its bound in the units of the surrogate, the lower bound of the
        master, and the number of cuts.
    """
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix

    n, m, t, g = s.n, s.m, s.theta, s.grid
    T = s.table(t[3])
    # Covariance of interval v of variable j with each box solved.
    F = (
        np.stack(
            [
                (
                    np.exp(t[0]) * np.outer(g[s.Z[:, j]], g)
                    + np.exp(t[1]) * T[s.Z[:, j]]
                    + np.exp(t[5]) * np.outer(g[s.Z[:, j]] ** 2, g**2)
                )
                / n
                for j in range(n)
            ],
            1,
        ).reshape(len(s.Z), n * m)
        + np.exp(t[0]) / n
    )
    c = np.tile((np.exp(t[0]) * (1 + g**2) + np.exp(t[1]) + np.exp(t[5]) * g**4) / n, n)
    linear = F.T @ s.weights
    W = solve_triangular(s.cho[0], F, lower=True, check_finite=False)
    N = n * m
    onehot = np.zeros((n, N + 1))
    for j in range(n):
        onehot[j, j * m : (j + 1) * m] = 1
    rows, low = [], []
    integrality = np.r_[np.ones(N), 0]
    bounds = Bounds(
        np.r_[np.zeros(N), -np.inf if False else -1e4], np.r_[np.ones(N), 0.0]
    )
    encode = lambda z: np.eye(m)[z].ravel()

    def cut(a):
        w = W @ a
        sd = np.sqrt(max(c @ a - w @ w, 1e-12))
        grad = (0.5 * c - W.T @ w) / sd
        # eta >= -kappa (sd + grad (x - a))
        rows.append(np.r_[kappa * grad, 1.0])
        low.append(-kappa * (sd - grad @ a))
        return linear @ a - kappa * sd

    best, value, bound = None, np.inf, -np.inf
    if kappa:
        for z in start:
            v = cut(encode(z))
            if z.tobytes() not in excluded and v < value:
                best, value = z, v
    n_cuts = 0
    seen = set(excluded)
    nogoods = []
    while n_cuts < max_cuts:
        A = np.array(rows + nogoods) if rows or nogoods else np.zeros((0, N + 1))
        L = np.array(low + [-(n - 1.0)] * len(nogoods))
        constraints = [LinearConstraint(csr_matrix(onehot), 1, 1)]
        if len(A):
            constraints.append(LinearConstraint(csr_matrix(A), L, np.inf))
        r = milp(
            np.r_[linear, 1.0],
            integrality=integrality,
            bounds=bounds if kappa else Bounds(np.zeros(N + 1), np.r_[np.ones(N), 0.0]),
            constraints=constraints,
            options={"mip_rel_gap": 1e-6, "time_limit": 20},
        )
        if r.x is None:
            break
        n_cuts += 1
        z = r.x[:N].reshape(n, m).argmax(1)
        a = encode(z)
        bound = r.mip_dual_bound if r.mip_dual_bound is not None else r.fun
        if z.tobytes() in excluded:
            # A box already solved is removed, as the master of the method does.
            nogoods.append(np.r_[-a, 0.0])
            continue
        v = cut(a) if kappa else linear @ a
        if v < value:
            best, value = z, v
        if value - bound <= tol:
            break
    return best, value, bound, n_cuts


def separable_cut(s, kappa):
    """Return the coefficients of the additive surrogate over the one-hot vector.

    The coefficient of an interval of a variable is the posterior mean of the
    function of that variable less kappa times its own posterior standard
    deviation, so that the whole bound is one linear cut.
    """
    n, m, t, g = s.n, s.m, s.theta, s.grid
    T = s.table(t[3])
    F = np.stack(
        [
            (
                np.exp(t[0]) * np.outer(g[s.Z[:, j]], g)
                + np.exp(t[1]) * T[s.Z[:, j]]
                + np.exp(t[5]) * np.outer(g[s.Z[:, j]] ** 2, g**2)
            )
            / n
            for j in range(n)
        ],
        1,
    ).reshape(len(s.Z), n * m)
    prior = np.tile((np.exp(t[0]) * g**2 + np.exp(t[1]) + np.exp(t[5]) * g**4) / n, n)
    W = solve_triangular(s.cho[0], F, lower=True, check_finite=False)
    return F.T @ s.weights - kappa * np.sqrt(np.maximum(prior - (W * W).sum(0), 0))


def solve_master(cost, n, m, excluded):
    """Minimize one linear cut over the boxes not excluded, with the MILP."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix, kron, eye

    N = n * m
    E = np.array([np.frombuffer(z, dtype=np.int64) for z in excluded])
    A = np.eye(m)[E].reshape(len(E), N)
    r = milp(
        cost,
        integrality=np.ones(N),
        bounds=Bounds(0, 1),
        constraints=[
            LinearConstraint(kron(eye(n), np.ones((1, m))).tocsr(), 1, 1),
            LinearConstraint(csr_matrix(A), -np.inf, n - 1),
        ],
    )
    return None if r.x is None else r.x.reshape(n, m).argmax(1)


def cuts_master(
    s, kappa, excluded, start, max_iter=5, nodes=50, gap=0.02, center=None, radius=0
):
    """Minimize the surrogate bound by outer approximation over the one-hot vector.

    The method of the package applied to the surrogate, whose evaluations are
    free. The slope of a cut for an interval is the change of the surrogate when
    one variable takes this interval, so that a cut is exact at the boxes at a
    Hamming distance of one. Each cut is then lowered by the least multiple of the
    Hamming distance that puts it below every value of the surrogate known, which
    is the adaptive repair of the method. The mixed-integer program minimizes the
    largest cut over the boxes not excluded; its solution gives the next cut. With a
    center, only the boxes at a Hamming distance of at most the radius are allowed.

    Returns:
        The best box, its value, and the number of mixed-integer programs.
    """
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix, eye, hstack, kron

    n, m = s.n, s.m
    N = n * m
    eyem = np.eye(m)
    known, values = [], []
    centers, slopes, best, value = [], [], None, np.inf

    def add(z):
        nonlocal best, value
        C = np.concatenate([z[None], neighbours(z, m, 1)])
        q = (s.predict(C, kappa) - s.mean) / s.std
        delta = np.zeros((n, m))
        j = np.repeat(np.arange(n), m - 1)
        delta[j, C[1:][np.arange(len(j)), j]] = q[1:] - q[0]
        centers.append((z, q[0]))
        slopes.append(delta)
        known.append(C)
        values.append(q)
        for i in np.argsort(q, kind="stable"):
            if q[i] >= value:
                break
            if C[i].tobytes() not in excluded and (
                center is None or (C[i] != center).sum() <= radius
            ):
                best, value = C[i], q[i]
                break

    for z in start:
        add(z)
    E = np.array([np.frombuffer(z, dtype=np.int64) for z in excluded])
    nogood = hstack([
        csr_matrix(eyem[E].reshape(len(E), N)),
        csr_matrix((len(E), 1)),
    ]).tocsr()
    onehot = hstack([kron(eye(n), np.ones((1, m))), csr_matrix((n, 1))]).tocsr()
    region = []
    if center is not None:
        row = csr_matrix(np.r_[eyem[center].ravel(), 0.0])
        region = [LinearConstraint(row, n - radius, np.inf)]
    visited = {z.tobytes() for z in start}
    iteration = 0
    for iteration in range(1, max_iter + 1):
        K, q = np.concatenate(known), np.concatenate(values)
        rows, low = [], []
        for (z, v), delta in zip(centers, slopes):
            cut = v + delta[np.arange(n)[None], K].sum(1)
            h = (K != z).sum(1)
            # The adaptive repair; the cut is exact at one change of variable.
            far = h > 0
            c = max(0.0, ((cut - q)[far] / h[far]).max()) if far.any() else 0.0
            a = eyem[z].ravel()
            # eta - (delta + c a_k) . a >= v - c n
            rows.append(np.r_[-(delta.ravel() + c * a), 1.0])
            low.append(v - c * n)
        r = milp(
            np.r_[np.zeros(N), 1.0],
            integrality=np.r_[np.ones(N), 0],
            bounds=Bounds(np.r_[np.zeros(N), -1e4], np.r_[np.ones(N), 1e4]),
            constraints=[
                LinearConstraint(onehot, 1, 1),
                LinearConstraint(nogood, -np.inf, n - 1),
                LinearConstraint(np.array(rows), low, np.inf),
                *region,
            ],
            options={"node_limit": nodes, "mip_rel_gap": gap},
        )
        if r.x is None:
            break
        z = r.x[:N].reshape(n, m).argmax(1)
        if z.tobytes() in visited:
            break
        visited.add(z.tobytes())
        add(z)
    return best, value, iteration


def neighbours(z, m, radius):
    """Return the boxes at a Hamming distance of at most two."""
    n = len(z)
    one = np.repeat(z[None], n * (m - 1), 0)
    j = np.repeat(np.arange(n), m - 1)
    v = np.array([k for i in range(n) for k in range(m) if k != z[i]])
    one[np.arange(len(j)), j] = v
    if radius < 2:
        return one
    a, b = np.triu_indices(len(j), 1)
    keep = j[a] != j[b]
    a, b = a[keep], b[keep]
    two = np.repeat(z[None], len(a), 0)
    r = np.arange(len(a))
    two[r, j[a]] = v[a]
    two[r, j[b]] = v[b]
    return np.concatenate([one, two])


def covering_boxes(start, m, covers):
    """Return the box of the starting point and boxes covering every interval.

    Each cover is a Latin design: every interval of every variable appears once.
    The orders are the ranks of a Kronecker sequence, shifted cyclically so that
    the first box is that of the starting point. No random number is used.
    """
    n = len(start)
    primes = [
        p for p in range(2, 1000) if all(p % q for q in range(2, int(p**0.5) + 1))
    ][:n]
    boxes = []
    for c in range(covers):
        k = np.arange(1 + c * m, 1 + (c + 1) * m)[:, None]
        rank = np.argsort(
            np.argsort((k * np.sqrt(np.array(primes))) % 1.0, axis=0), axis=0
        )
        boxes.append((start + rank - (rank[0] if c == 0 else 0)) % m)
    boxes = np.concatenate(boxes)
    _, first = np.unique(boxes, axis=0, return_index=True)
    return boxes[np.sort(first)]


def random_covering_boxes(start, m, covers, seed):
    """Return the starting box and random boxes covering every interval.

    As ``covering_boxes``, but the order of the intervals of each variable in each
    cover is a random permutation.
    """
    generator = np.random.default_rng(seed)
    boxes = []
    for cover in range(covers):
        rank = np.argsort(generator.random((m, len(start))), axis=0)
        boxes.append((start + rank - (0 if cover else rank[0])) % m)
    boxes = np.concatenate(boxes)
    _, first = np.unique(boxes, axis=0, return_index=True)
    return boxes[np.sort(first)]


def install_design(covers, seed=None):
    def build_doe(self, n, algorithm="lhs", x0=None):
        sizes = [
            self.n_catalogues[v]
            for v in self.design_space.variable_names
            for _ in range(self.n_members[v])
        ]
        d, m = len(sizes), sizes[0]
        start = np.asarray(x0, float).reshape(d, m).argmax(1)
        if seed is None:
            Z = covering_boxes(start, m, covers)
        else:
            Z = random_covering_boxes(start, m, covers, seed)
        return np.eye(m)[Z].reshape(len(Z), d * m)

    core.OuterApproximationOptimizer.build_doe = build_doe


STATS = []


def install(model, region, kappa):
    original = core.OuterApproximationOptimizer._solve_milp
    state = {"n_fit": -1}

    def solve(self, *args, **kw):
        step = kw.get("current_step", args[-1])
        sizes = [
            self.n_catalogues[v]
            for v in self.design_space.variable_names
            if not self.design_space.hypercube[v]
            for _ in range(self.n_members[v])
        ]
        n, m = len(sizes), sizes[0]
        code = lambda g: (
            np
            .array([np.asarray(a, float).ravel() for a in g])
            .reshape(-1, n, m)
            .argmax(2)
        )
        Z = code(args[1])
        f = np.array([float(np.real(np.ravel(v)[0])) for v in args[2]])
        cur = np.asarray(args[13], float).reshape(n, m).argmax(1)
        solved = {z.tobytes() for z in Z}
        others = [z for g in (args[9], args[11]) if len(g) for z in code(g)]
        pending = list(
            {z.tobytes(): z for z in others if z.tobytes() not in solved}.values()
        )
        excluded = solved | {z.tobytes() for z in pending}
        s = state.setdefault("s", Surrogate(model, n, m))
        new = len(f) != state["n_fit"]
        if new:
            state["n_fit"], state["probe"] = len(f), 0
        else:
            state["probe"] += 1
        s.fit(Z, f, new)
        if pending:
            # Kriging believer: the boxes chosen but not solved take their prediction.
            P = np.array(pending)
            s.fit(np.concatenate([Z, P]), np.concatenate([f, s.predict(P, 0.0)]), False)
        k = kappa * min(state["probe"], 3) / 3
        radius = min(2, max(1, int(step + 1e-9)))

        def pick(C):
            C = C[[z.tobytes() not in excluded for z in C]] if len(C) else C
            if not len(C):
                return None, np.inf
            q = s.predict(C, k)
            i = int(np.argmin(q))
            return C[i], q[i]

        if region == "oa":
            # As starting cuts, the best boxes solved and those pending.
            first = [z for z in Z[np.argsort(f, kind="stable")[:3]]]
            best, value, bound, n_cuts = outer_approximation(s, k, excluded, first)
            STATS.append((k, n_cuts, value - bound))
        elif region == "cut" or (region == "mix" and state["probe"] % 2):
            first = [z for z in Z[np.argsort(f, kind="stable")[:3]]]
            best, value, n_milp = cuts_master(s, k, excluded, first)
            STATS.append((k, n_milp, np.nan))
        elif region == "wide":
            center = Z[np.argmin(f)]
            first = [z for z in Z[np.argsort(f, kind="stable")[:3]]]
            best, value, n_milp = cuts_master(
                s, k, excluded, first, center=center, radius=-(-n // 4)
            )
            STATS.append((k, n_milp, np.nan))
        elif region == "sep":
            best, value = solve_master(separable_cut(s, k), n, m, excluded), 0.0
        elif region in ("tr", "mix"):
            best, value = pick(neighbours(cur, m, radius))
        else:
            best, value = None, np.inf
            for z in Z[np.argsort(f, kind="stable")[:3]]:
                # Descent on the surrogate, one variable at a time, then a pair.
                here, at = z, np.inf
                for _ in range(3 * n):
                    C = neighbours(here, m, 1)
                    q = s.predict(C, k)
                    i = int(np.argmin(q))
                    if q[i] >= at - 1e-12:
                        break
                    here, at = C[i], q[i]
                c, q = pick(
                    np.concatenate([
                        here[None],
                        neighbours(here, m, 2 if n <= 10 else 1),
                    ])
                )
                if q < value:
                    best, value = c, q
        if best is None:
            return original(self, *args, **kw)
        alpha = np.zeros((n, m))
        alpha[np.arange(n), best] = 1.0
        # The surrogate is no lower bound: it must not end the run by its gap.
        return alpha.ravel(), -np.inf, True

    core.OuterApproximationOptimizer._solve_milp = solve


def run_all(out, modes, dim, problems, seeds):
    import os
    import subprocess
    from concurrent.futures import ThreadPoolExecutor
    from pathlib import Path

    path = Path(out)
    path.parent.mkdir(parents=True, exist_ok=True)
    done = (
        {
            (r["mode"], r["problem"], r["seed"])
            for r in map(json.loads, path.read_text().splitlines())
        }
        if path.exists()
        else set()
    )
    tasks = [
        (o, p, s)
        for s in map(int, seeds.split(","))
        for p in problems.split(",")
        for o in modes.split(",")
        if (o, p, s) not in done
    ]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "PYTHONPATH": "src:.",
        # The order of a set of boxes, that of the constraints of the programs.
        "PYTHONHASHSEED": "0",
    }

    def launch(t):
        q = subprocess.run(
            [
                sys.executable,
                "-m",
                "benchmarks.surrogate_master",
                t[0],
                t[1],
                dim,
                str(t[2]),
            ],
            env=env,
            capture_output=True,
            text=True,
        )
        lines = [x[7:] for x in q.stdout.splitlines() if x.startswith("RESULT ")]
        if not lines:
            print("FAILED", t, q.stderr[-700:], flush=True)
            return
        with path.open("a") as f:
            f.write(lines[0] + "\n")

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        list(pool.map(launch, tasks))
    print("ALL DONE", len(path.read_text().splitlines()), "runs in", out)


def oa_summary():
    if not STATS:
        return {}
    a = np.array(STATS, float)
    out = {
        "solves": len(a),
        "milps_median": float(np.median(a[:, 1])),
        "milps_max": float(a[:, 1].max()),
    }
    if not np.isnan(a[:, 2]).any():
        out |= {
            "certified": float((a[:, 2] <= 1.001e-3).mean()),
            "gap_max": float(a[:, 2].max()),
        }
    return {"oa": out}


INTERVALS = int(os.environ.get("INTERVALS", "10"))


def run_polished(mode, problem, dim, seed, budget, sub_iter, reserve):
    """Run the method with loose sub-problems, then a local optimization.

    The last evaluations, `reserve` per variable, go to a local optimization over
    the whole design space from the best point found.
    """
    from contextlib import suppress

    from benchmarks import variants
    from benchmarks.baselines import BudgetedCounter, BudgetExceededError

    class Recorder(BudgetedCounter):
        x = None

        def objective(self, x):
            before = self.best
            value = super().objective(x)
            if value < before:
                self.x = np.array(x, float)
            return value

    counter = Recorder(problem, dim, budget - reserve * dim, True)
    settings = {"sweep": {"sub_problem_max_iter": sub_iter}} if sub_iter else {}
    result = variants.run_swept(
        mode,
        problem,
        dim,
        seed,
        budget,
        n_subdivisions=INTERVALS,
        counter=counter,
        **settings,
    )
    before = counter.best
    if reserve:
        counter.budget = budget
        bounds = [(problem.lower_bound, problem.upper_bound)] * dim
        with suppress(BudgetExceededError):
            minimize(
                counter.objective,
                counter.x,
                jac=counter.gradient,
                method="L-BFGS-B",
                bounds=bounds,
                options={"ftol": 1e-15, "gtol": 1e-10},
            )
    return counter.best, counter.cost(dim, True), before, counter.history(dim, True)


BUDGET = int(os.environ.get("BUDGET", "2500"))


def main(mode, prob, dim, seed, budget=BUDGET):
    from benchmarks import variants
    from benchmarks.data_profiles import compact_history
    from benchmarks.problems import PROBLEMS

    t = time.time()
    if mode.count("_") == 5:
        # model_region_kappa_covers_iterations-of-a-box_final-evaluations-per-variable
        model, region, kappa, covers, sub_iter, reserve = mode.split("_")
        install_design(
            int(covers.removesuffix("r")), seed if covers.endswith("r") else None
        )
        master = nullcontext()
        if model == "random":
            master = variants._master_replaced("random_box", seed)
        else:
            install(model, region, float(kappa))
        with master:
            best, cost, before, history = run_polished(
                mode, PROBLEMS[prob], dim, seed, budget, int(sub_iter), int(reserve)
            )
        print(
            "\nRESULT "
            + json.dumps({
                "mode": mode,
                "problem": prob,
                "dim": dim,
                "seed": seed,
                "best": float(best),
                "cost": int(cost),
                "t": round(time.time() - t, 1),
                "before_polish": float(before),
                "history": compact_history(map(float, history)),
                **oa_summary(),
            }),
            flush=True,
        )
        return
    if mode == "random":
        with variants._master_replaced("random_box", seed):
            r = variants.run_swept(
                mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=10
            )
    elif mode == "two":
        r = variants.run_swept(
            mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=2
        )
    else:
        model, region, kappa, *covers = mode.split("_")
        if covers:
            install_design(int(covers[0]))
        install(model, region, float(kappa))
        r = variants.run_swept(
            mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=10
        )
    print(
        "\nRESULT "
        + json.dumps({
            "mode": mode,
            "problem": prob,
            "dim": dim,
            "seed": seed,
            "best": float(r.best),
            "cost": int(r.cost_adjoint),
            "t": round(time.time() - t, 1),
            **oa_summary(),
        }),
        flush=True,
    )


if __name__ == "__main__":
    if sys.argv[1] == "all":
        run_all(*sys.argv[2:])
    else:
        main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))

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

Modes: ``random`` (random box in the trust region), or ``<model>_<region>_<kappa>``
with model among ``quad`` (full quadratic in the interval indices), ``add`` (one
free smooth function per variable, linear in the one-hot variables), ``gp``
(``add`` and a product kernel), ``cat`` (as ``gp`` with unordered intervals),
region ``tr`` (trust region of the probe) or ``all``, and kappa the largest
weight of the standard deviation, spread over the probes. No random number.

Usage:
    python -m benchmarks.surrogate_master <mode> <problem> <dimension> <seed>
    python -m benchmarks.surrogate_master all <out.jsonl> <modes> <dimension> <problems> <seeds>
"""
# ruff: noqa
import json
import sys
import time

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
            return K + np.exp(t[1]) * ((g[A] ** 2) @ (g[B] ** 2).T / n) + np.exp(t[2]) * (dot / n) ** 2
        T = self.table(t[3])
        K = K + np.exp(t[1]) * sum(T[A[:, j][:, None], B[:, j][None]] for j in range(n)) / n
        if self.model != "cat":
            K = K + np.exp(t[5]) * ((g[A] ** 2) @ (g[B] ** 2).T / n)
        if self.model in ("gp", "cat"):
            r2 = sum(self.dist[A[:, j][:, None], B[:, j][None]] ** 2 for j in range(n)) / n
            r = np.sqrt(5 * r2) / np.exp(t[4])
            K = K + np.exp(t[2]) * (1 + r + r * r / 3) * np.exp(-r)
        return K

    def diag(self, t, A):
        g2 = (self.grid[A] ** 2)
        s = g2.sum(1) / self.n
        q = (g2 ** 2).sum(1) / self.n
        d = np.exp(t[0]) * (1 + s)
        if self.model == "quad":
            return d + np.exp(t[1]) * q + np.exp(t[2]) * s ** 2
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
            return 0.5 * a @ a + np.log(np.diag(L)).sum() + 0.5 * (((t - prior) / 3) ** 2).sum()

        if self.theta is None or optimize:
            start = prior if self.theta is None else self.theta
            self.theta = minimize(nll, start, method="L-BFGS-B", bounds=bounds, options={"maxiter": 15}).x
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
            mu = mu - kappa * np.sqrt(np.maximum(self.diag(self.theta, A) - (w * w).sum(0), 0))
        return self.mean + self.std * mu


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
        code = lambda g: np.array([np.asarray(a, float).ravel() for a in g]).reshape(-1, n, m).argmax(2)
        Z = code(args[1])
        f = np.array([float(np.real(np.ravel(v)[0])) for v in args[2]])
        cur = np.asarray(args[13], float).reshape(n, m).argmax(1)
        solved = {z.tobytes() for z in Z}
        others = [z for g in (args[9], args[11]) if len(g) for z in code(g)]
        pending = list({z.tobytes(): z for z in others if z.tobytes() not in solved}.values())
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

        if region == "tr":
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
                c, q = pick(np.concatenate([here[None], neighbours(here, m, 2 if n <= 10 else 1)]))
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
    done = {(r["mode"], r["problem"], r["seed"]) for r in map(json.loads, path.read_text().splitlines())} if path.exists() else set()
    tasks = [(o, p, s) for s in map(int, seeds.split(",")) for p in problems.split(",") for o in modes.split(",") if (o, p, s) not in done]
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "PYTHONPATH": "src:."}

    def launch(t):
        q = subprocess.run([sys.executable, "-m", "benchmarks.surrogate_master", t[0], t[1], dim, str(t[2])], env=env, capture_output=True, text=True)
        lines = [x[7:] for x in q.stdout.splitlines() if x.startswith("RESULT ")]
        if not lines:
            print("FAILED", t, q.stderr[-700:], flush=True)
            return
        with path.open("a") as f:
            f.write(lines[0] + "\n")

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        list(pool.map(launch, tasks))
    print("ALL DONE", len(path.read_text().splitlines()), "runs in", out)


def main(mode, prob, dim, seed, budget=2500):
    from benchmarks import variants
    from benchmarks.problems import PROBLEMS

    t = time.time()
    if mode == "random":
        with variants._master_replaced("random_box", seed):
            r = variants.run_swept(mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=10)
    else:
        model, region, kappa = mode.split("_")
        install(model, region, float(kappa))
        r = variants.run_swept(mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=10)
    print("\nRESULT " + json.dumps({"mode": mode, "problem": prob, "dim": dim, "seed": seed, "best": float(r.best), "cost": int(r.cost_adjoint), "t": round(time.time() - t, 1)}), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "all":
        run_all(*sys.argv[2:])
    else:
        main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))

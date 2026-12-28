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

"""Bayesian optimization with local search, after Gao, Yu and Li (2020).

BOwLS learns, with a Gaussian process, the value reached by a local search as a
function of its starting point, over the continuous design space, and starts the
next local search where the acquisition function is best. There are no boxes: the
local search is only bounded by the design space. The article gives neither a
code, a kernel nor an acquisition function; the modes below are the choices tried.

Modes ``bowls-<model>-<search>``:

- model ``iso`` or ``ard`` (Matérn 5/2, one length or one per variable, expected
  improvement, one start at a time), or ``own`` (the covariance of the surrogate
  master, with continuous coordinates, and its lower confidence bounds, four
  starts at a time);
- search ``5`` or ``10`` (iterations of L-BFGS-B), ``conv`` (L-BFGS-B to convergence)
  or ``slsqp`` (10 iterations of SLSQP, the search of the boxes), over the variables
  scaled to [0, 1].

Everything else is that of the masters of ``master_solvers``: the budget, the final
local optimization, and the first starts, which are the centres of the 20 covering
boxes. Usage: as ``benchmarks.master_solvers``.
"""

# ruff: noqa
import json
import os
import subprocess
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve, cholesky, solve_triangular
from scipy.optimize import minimize
from scipy.stats import norm

from benchmarks import surrogate_master as sm

BUDGET, COVERS, RESERVE, M = 2500, 2, 10, 10


class Own:
    """The surrogate of the master, over continuous coordinates in [0, 1]."""

    bounds = [(-6, 6)] * 3 + [(-2.5, 2), (-2.5, 2), (-6, 6), (-9, 0)]
    prior = np.array([-1, 0, -1, -0.5, -0.5, -1, -4.0])

    def __init__(self, n):
        self.n, self.theta = n, None

    def kernel(self, t, A, B):
        A, B, n = 2 * A - 1, 2 * B - 1, self.n
        D = np.abs(A[:, None] - B[None])
        r = np.sqrt(5) * D / np.exp(t[3])
        s = np.sqrt(5 * (D**2).sum(2) / n) / np.exp(t[4])
        return (
            np.exp(t[0]) * (1 + A @ B.T / n)
            + np.exp(t[1]) * ((1 + r + r * r / 3) * np.exp(-r)).sum(2) / n
            + np.exp(t[5]) * (A**2) @ (B**2).T / n
            + np.exp(t[2]) * (1 + s + s * s / 3) * np.exp(-s)
        )

    def diag(self, t, A):
        q = (2 * A - 1) ** 2
        return (
            np.exp(t[0]) * (1 + q.sum(1) / self.n)
            + np.exp(t[1])
            + np.exp(t[5]) * (q**2).sum(1) / self.n
            + np.exp(t[2])
        )

    def fit(self, X, y, optimize):
        med = np.median(y)
        y = np.minimum(y, med + 2 * max(med - y.min(), 1e-12))
        self.X, self.mean, self.std = X, y.mean(), max(y.std(), 1e-12)
        v = (y - self.mean) / self.std

        def nll(t):
            K = self.kernel(t, X, X)
            K[np.diag_indices_from(K)] += np.exp(t[6]) + 1e-8
            try:
                L = cholesky(K, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                return 1e10
            a = solve_triangular(L, v, lower=True, check_finite=False)
            return (
                0.5 * a @ a
                + np.log(np.diag(L)).sum()
                + 0.5 * (((t - self.prior) / 3) ** 2).sum()
            )

        if self.theta is None or optimize:
            self.theta = minimize(
                nll,
                self.prior if self.theta is None else self.theta,
                method="L-BFGS-B",
                bounds=self.bounds,
                options={"maxiter": 15},
            ).x
        K = self.kernel(self.theta, X, X)
        K[np.diag_indices_from(K)] += np.exp(self.theta[6]) + 1e-8
        self.cho = cho_factor(K, lower=True, check_finite=False)
        self.weights = cho_solve(self.cho, v)

    def predict(self, A):
        k = self.kernel(self.theta, A, self.X)
        w = solve_triangular(self.cho[0], k.T, lower=True, check_finite=False)
        s = np.sqrt(np.maximum(self.diag(self.theta, A) - (w * w).sum(0), 0))
        return self.mean + self.std * (k @ self.weights), self.std * s


class Matern:
    """A Gaussian process of kernel Matérn 5/2 with a noise term."""

    def __init__(self, n, ard):
        from sklearn.gaussian_process import GaussianProcessRegressor
        from sklearn.gaussian_process.kernels import (
            ConstantKernel,
            Matern as Kernel,
            WhiteKernel,
        )

        length = np.full(n, 0.5 * np.sqrt(n)) if ard else 0.5 * np.sqrt(n)
        kernel = ConstantKernel(1.0, (1e-3, 1e3)) * Kernel(
            length, (1e-2, 1e2), nu=2.5
        ) + WhiteKernel(1e-4, (1e-8, 1.0))
        self.gp = GaussianProcessRegressor(kernel, normalize_y=True, alpha=1e-10)

    def fit(self, X, y, optimize):
        self.gp.fit(X, y)
        self.gp.kernel = self.gp.kernel_  # the next fit starts from this optimum

    def predict(self, A):
        return self.gp.predict(A, return_std=True)


def search(score, X, y, rng):
    """Minimize a score of [0, 1]^n: random points, points around the best, L-BFGS-B."""
    n = X.shape[1]
    best = X[np.argsort(y, kind="stable")[:3]]
    C = np.concatenate([
        rng.random((1500, n)),
        np.clip(
            np.repeat(best, 200, 0)
            + rng.normal(0, 0.1, (600, n)) * (rng.random((600, n)) < 0.3),
            0,
            1,
        ),
    ])
    q = score(C)
    h = 1e-5

    def both(x):
        P = np.concatenate([x[None], x + h * np.eye(n), x - h * np.eye(n)])
        v = score(P)
        return v[0], (v[1 : n + 1] - v[n + 1 :]) / (2 * h)

    x, value = None, np.inf
    for i in np.argsort(q, kind="stable")[:4]:
        r = minimize(
            both,
            C[i],
            jac=True,
            method="L-BFGS-B",
            bounds=[(0, 1)] * n,
            options={"maxiter": 30},
        )
        if r.fun < value:
            x, value = np.clip(r.x, 0, 1), r.fun
    return x


def main(mode, prob, dim, seed):
    from benchmarks.baselines import (
        BudgetedCounter,
        BudgetExceededError,
        _starting_point,
    )
    from benchmarks.problems import PROBLEMS

    warnings.filterwarnings("ignore")
    start = time.time()
    _, model, iterations = mode.split("-")
    problem = PROBLEMS[prob]
    low, width = problem.lower_bound, problem.upper_bound - problem.lower_bound
    rng = np.random.default_rng(seed)

    class Recorder(BudgetedCounter):
        x = None

        def objective(self, x):
            before = self.best
            value = super().objective(x)
            if value < before:
                self.x = np.array(x, float)
            return value

    counter = Recorder(problem, dim, BUDGET - RESERVE * dim, True)
    method = "SLSQP" if iterations == "slsqp" else "L-BFGS-B"
    options = {
        "conv": {"maxiter": 1000, "ftol": 1e-9, "gtol": 1e-6},
        "slsqp": {"maxiter": 10},
    }.get(iterations) or {"maxiter": int(iterations)}

    def local(u):
        r = minimize(
            lambda v: float(counter.objective(low + width * v)),
            u,
            jac=lambda v: (
                width * np.asarray(counter.gradient(low + width * v), float).ravel()
            ),
            method=method,
            bounds=[(0, 1)] * dim,
            options=options,
        )
        return float(r.fun)

    X, y = [], []
    first = (
        np
        .floor((_starting_point(problem, dim, seed) - low) / width * M)
        .astype(int)
        .clip(0, M - 1)
    )
    with suppress(BudgetExceededError):
        for z in sm.covering_boxes(first, M, COVERS):
            u = (z + 0.5) / M
            y.append(local(u))
            X.append(u)
        gp = Own(dim) if model == "own" else Matern(dim, model == "ard")
        while True:
            A, b = np.array(X), np.array(y)
            gp.fit(A, b, True)
            batch = []
            for k in range(4 if model == "own" else 1):
                if batch:
                    P = np.array(batch)
                    gp.fit(
                        np.concatenate([A, P]),
                        np.concatenate([b, gp.predict(P)[0]]),
                        False,
                    )

                def score(C):
                    mu, s = gp.predict(C)
                    if model == "own":
                        return (mu - k * s) / max(b.std(), 1e-12)
                    s = np.maximum(s, 1e-12)
                    g = (b.min() - mu) / s
                    # The logarithm of the expected improvement, minimized with its sign changed.
                    return -np.log(
                        np.maximum(
                            s * (g * norm.cdf(g) + norm.pdf(g)) / max(b.std(), 1e-12),
                            1e-300,
                        )
                    )

                batch.append(search(score, A, b, rng))
            for u in batch:
                y.append(local(u))
                X.append(u)
    before = counter.best
    counter.budget = BUDGET
    with suppress(BudgetExceededError):
        minimize(
            counter.objective,
            counter.x,
            jac=counter.gradient,
            method="L-BFGS-B",
            bounds=[(low, low + width)] * dim,
            options={"ftol": 1e-15, "gtol": 1e-10},
        )
    print(
        "\nRESULT "
        + json.dumps({
            "mode": mode,
            "problem": prob,
            "dim": dim,
            "seed": seed,
            "best": float(counter.best),
            "cost": int(counter.cost(dim, True)),
            "t": round(time.time() - start, 1),
            "before_polish": float(before),
            "boxes": len(y),
            "best_cover": float(min(y[:20])),
        }),
        flush=True,
    )


def run_all(out, modes, dim, problems, seeds):
    path = Path(out)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()
    done = {
        (r["mode"], r["problem"], r["seed"])
        for r in map(json.loads, path.read_text().splitlines())
    }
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
        "MKL_NUM_THREADS": "1",
    }

    def launch(t):
        q = subprocess.run(
            [sys.executable, "-m", "benchmarks.bowls", t[0], t[1], dim, str(t[2])],
            env=env,
            capture_output=True,
            text=True,
        )
        lines = [x[7:] for x in q.stdout.splitlines() if x.startswith("RESULT ")]
        if not lines:
            print("FAILED", t, q.stderr[-1500:], flush=True)
            return
        with path.open("a") as f:
            f.write(lines[0] + "\n")

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        list(pool.map(launch, tasks))
    print("ALL DONE", len(path.read_text().splitlines()), "runs in", out)


if __name__ == "__main__":
    if sys.argv[1] == "all":
        run_all(*sys.argv[2:])
    else:
        main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))

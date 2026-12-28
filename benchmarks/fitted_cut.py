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
"""Prototype: a master whose affine cut is fitted to every box visited.

Usage:
    python -m benchmarks.fitted_cut <mode> <problem> <dimension> <seed>
    python -m benchmarks.fitted_cut all <out.jsonl> <dimension> <problems> <seeds>

``all`` runs the modes ``random`` and ``fit_1_2_0.2``, one process per run on all
the processors, and skips the runs already in the file, so that it resumes.
"""

# ruff: noqa
import sys, json, itertools, time
import numpy as np
from gemseo_bilevel_outer_approximation.algos.opt.core import (
    outer_approximation_optimizer as core,
)
from benchmarks import variants
from benchmarks.problems import PROBLEMS


def install(lam, c, tau):
    orig = core.OuterApproximationOptimizer._solve_milp

    def solve(self, *args, **kw):
        step = kw.get("current_step", args[-1])
        radius = min(2, max(1, int(step + 1e-9)))
        sizes = [
            self.n_catalogues[v]
            for v in self.design_space.variable_names
            if not self.design_space.hypercube[v]
            for _ in range(self.n_members[v])
        ]
        n, m = len(sizes), sizes[0]
        X = np.array([np.asarray(a, float).ravel() for a in args[1]])
        f = np.array([float(np.real(np.ravel(v)[0])) for v in args[2]])
        inc = np.asarray(args[13], float).ravel()
        cur = inc.reshape(n, m).argmax(1)
        excluded = {
            np.asarray(a, float).ravel().astype(np.int8).tobytes()
            for g in (args[1], args[9], args[11])
            for a in g
        }
        # deterministic weighted ridge fit of an affine cut, through the incumbent
        best = f.min()
        spread = max(np.ptp(f), 1e-300)
        d = n - X @ inc
        w = np.exp(-d / (tau * n)) if tau else np.ones(len(f))
        D = X - inc
        y = f - best
        K = (D * w[:, None]).T @ D
        s = np.linalg.solve(K + lam * np.eye(n * m), (D * w[:, None]).T @ y)
        count = X.sum(0)
        rung = min(1.0, max(0.0, self.min_dfk / (10 * spread)))
        sd = np.sqrt(np.average((y - np.average(y, weights=w)) ** 2, weights=w))
        g = (s - c * rung * sd / np.sqrt(1 + count)).reshape(n, m)
        gain = g - g[np.arange(n), cur][:, None]
        gain[np.arange(n), cur] = np.inf
        flat = gain.ravel()
        idx = np.arange(n * m)
        cand = [(flat, idx, None)]
        moves = [(np.array([flat]).T if False else None)]
        v1 = flat
        best_list = [(v1[i], (i,)) for i in idx if np.isfinite(v1[i])]
        if radius == 2:
            a, b = np.triu_indices(n * m, 1)
            keep = (a // m != b // m) & np.isfinite(flat[a]) & np.isfinite(flat[b])
            a, b = a[keep], b[keep]
            v = flat[a] + flat[b]
            o = np.argsort(v, kind="stable")[: len(excluded) + 1]
            best_list += [(v[i], (a[i], b[i])) for i in o]
        for val, mv in sorted(best_list, key=lambda t: (t[0], t[1])):
            alpha = inc.copy().reshape(n, m)
            for i in mv:
                alpha[i // m] = 0
                alpha[i // m, i % m] = 1
            alpha = alpha.ravel()
            if alpha.astype(np.int8).tobytes() not in excluded:
                return alpha, best + val, True
        return orig(self, *args, **kw)

    core.OuterApproximationOptimizer._solve_milp = solve


def run_all(out, dim, problems, seeds):
    import os, subprocess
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
        (m, p, s)
        for s in map(int, seeds.split(","))
        for m in ("random", "fit_1_2_0.2")
        for p in problems.split(",")
        if (m, p, s) not in done
    ]
    env = {**os.environ, "OMP_NUM_THREADS": "1", "PYTHONPATH": "src:."}

    def launch(t):
        q = subprocess.run(
            [sys.executable, "-m", "benchmarks.fitted_cut", t[0], t[1], dim, str(t[2])],
            env=env,
            capture_output=True,
            text=True,
        )
        lines = [l[7:] for l in q.stdout.splitlines() if l.startswith("RESULT ")]
        if not lines:
            print("FAILED", t, q.stderr[-500:], flush=True)
            return
        with path.open("a") as f:
            f.write(lines[0] + "\n")

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        list(pool.map(launch, tasks))
    print("ALL DONE", len(path.read_text().splitlines()), "runs in", out)


if __name__ == "__main__" and sys.argv[1] == "all":
    run_all(*sys.argv[2:])
elif __name__ == "__main__":
    mode, prob, dim, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    t = time.time()
    budget = {5: 2500, 10: 2500, 20: 2500}[dim]
    if mode.startswith("fit"):
        lam, c, tau = map(float, mode.split("_")[1:])
        install(lam, c, tau)
        r = variants.run_swept(
            mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=10
        )
    elif mode == "random":
        with variants._master_replaced("random_box", seed):
            r = variants.run_swept(
                mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=10
            )
    else:
        r = variants.run_swept(
            mode, PROBLEMS[prob], dim, seed, budget, n_subdivisions=int(mode[1:])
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
            "t": time.time() - t,
        }),
        flush=True,
    )

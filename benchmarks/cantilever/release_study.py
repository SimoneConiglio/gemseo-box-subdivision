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
"""Run the algorithm with released bounds on the short cantilever.

The rules are those of :mod:`benchmarks.release.algorithm`. The local solver is MMA with
the volume constraint, from the center of the box, the sizes of the bars being those of the
initial design. An active bound of a box holds the solution back when the gradient of the
Lagrangian of the volume constraint points inwards; its multiplier is the least-squares one
over the free variables. A release is MMA over the whole design space from the solution of
the box. Same random initial designs, budget and final MMA as ``surrogate_study.py``.

Usage, from the GGP repository:
    python release_study.py <gp|tr> --start-seed <seed> --cap <iterations of a box>
        [--dist <distance>] [--reserve <designs>] --cache <file> --out <directory>
"""

# ruff: noqa
import argparse
import json
import sys
from contextlib import suppress
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_mma
import ggp_study as study
from surrogate_study import install_random_start, polish, sc2d, write
from benchmarks import surrogate_master as sm

PENALTY = 1000.0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("master", choices=("gp", "tr"))
    parser.add_argument("--cap", type=int, required=True)
    parser.add_argument("--release-cap", type=int, default=1800)
    parser.add_argument("--reserve", type=int, default=1080)
    parser.add_argument("--start-seed", type=int, required=True)
    parser.add_argument("--dist", type=float, default=0.25)
    parser.add_argument("--m", type=int, default=10)
    parser.add_argument("--budget", type=int, default=study.BUDGET)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    m = args.m
    name = f"release_{args.master}_{args.cap}_start_{args.start_seed}"

    from gemseo import create_design_space, create_scenario

    install_random_start(args.start_seed)
    study.select_preset(sc2d, study.PRESET)
    trace = study.Trace(args.budget - args.reserve, args.cache)
    trace.install()
    fast_mma.install(args.cache and args.cache.with_suffix(".mma"))
    spec = sc2d.load_spec()
    geometry, physics, x_init, _ = sc2d.build_disciplines(spec)
    sc2d._History(geometry, physics)
    J = np.sort(np.concatenate([np.arange(k, x_init.size, sc2d.VPC) for k in (0, 1, 4)]))
    n = J.size
    options = {**dict(spec.solver.options), "algo_name": spec.solver.algorithm}
    log = []

    def solve(x0, lo, hi, cap, kind):
        """Return the value of the solution, the solution and the reduced gradient."""
        before = len(trace.seen)
        space = create_design_space()
        space.add_variable(
            "x_vars", size=x0.size, lower_bound=lo, upper_bound=hi, value=np.clip(x0, lo, hi)
        )
        scenario = create_scenario(
            [geometry, physics],
            objective_name="compliance",
            design_space=space,
            formulation_name="MDF",
        )
        scenario.add_constraint(
            "volume", constraint_type="ineq", positive=False, value=0.0
        )
        scenario.execute(**{**options, "max_iter": cap})
        problem = scenario.formulation.optimization_problem
        rows = []
        for x, out in problem.database.items():
            if "compliance" in out and "volume" in out:
                c, v = (float(np.ravel(out[k])[0]) for k in ("compliance", "volume"))
                rows.append((c + PENALTY * max(0.0, v - study.TOLERANCE), v, x, out))
        value, volume, x, out = min(rows, key=lambda r: r[0])
        x = np.asarray(getattr(x, "wrapped_array", x), float).copy()
        gc, gv = (np.ravel(out.get("@" + k, np.zeros(x.size))) for k in ("compliance", "volume"))
        width = hi - lo
        free = (x > lo + 1e-3 * width) & (x < hi - 1e-3 * width)
        multiplier = 0.0
        if volume > -1e-3 and gv[free] @ gv[free] > 0:
            multiplier = max(0.0, -(gc[free] @ gv[free]) / (gv[free] @ gv[free]))
        log.append(dict(kind=kind, before=before, after=len(trace.seen), value=value))
        return value, x, gc + multiplier * gv

    Z, F, X = [], [], {}
    released, won, spent = set(), [1, 1], [0]
    index = lambda x: np.minimum((x[J] * m).astype(int), m - 1)

    def add(z, v, x, g):
        k = z.tobytes()
        if k in X:
            if v < X[k][0]:
                X[k] = (v, x, g)
                F[[q.tobytes() for q in Z].index(k)] = v
            return
        Z.append(z.copy())
        F.append(v)
        X[k] = (v, x, g)

    def box(z):
        lo, hi, x0 = np.zeros(x_init.size), np.ones(x_init.size), x_init.copy()
        lo[J], hi[J], x0[J] = z / m, (z + 1) / m, (z + 0.5) / m
        add(z, *solve(x0, lo, hi, args.cap, "box"))
        x = X[z.tobytes()][1][J] * m - z
        log[-1].update(
            box=z.tolist(),
            active=int(((x < 1e-3) | (x > 1 - 1e-3)).sum()),
            held=int(cut(z).sum()),
        )

    def cut(z):
        """The active bounds of the box, inside the domain, that hold the solution."""
        _, x, g = X[z.tobytes()]
        x, g = x[J], g[J]
        lo, hi, e = z / m, (z + 1) / m, 1e-3 / m
        return ((x <= lo + e) & (g > 0) & (z > 0)) | (
            (x >= hi - e) & (g < 0) & (z < m - 1)
        )

    def release(z):
        released.add(z.tobytes())
        v, x, _ = X[z.tobytes()]
        c, first = len(trace.seen), len(released) == 1
        try:
            w, y, g = solve(
                x, np.zeros(x.size), np.ones(x.size), args.release_cap, "release"
            )
        finally:
            spent[0] += len(trace.seen) - c
        won[0] += w <= min(F) and w < v - 1e-9 * abs(v) and not first
        q = index(y)
        add(q, w, y, g)
        released.add(q.tobytes())
        print("release", round(v, 5), "->", round(w, 5), len(trace.seen), flush=True)

    rng = np.random.default_rng([args.start_seed, 3])
    s = sm.Surrogate("gp", n, m)
    try:
        for z in sm.covering_boxes(index(x_init), m, 2):
            box(z)
        while True:
            C = [
                i
                for i in np.argsort(F, kind="stable")
                if Z[i].tobytes() not in released and cut(Z[i]).any()
            ]
            b = int(np.argmin(F))
            U = np.array([X[z.tobytes()][1][J] for z in Z])
            f = np.array(F)
            C = [
                i
                for i in C
                if i == b
                or not (
                    (f < f[i])
                    & (np.linalg.norm(U - U[i], axis=1) < args.dist * np.sqrt(n))
                ).any()
            ]
            if C and (C[0] == b or spent[0] < won[0] / sum(won) * len(trace.seen)):
                release(Z[C[0]])
                continue
            A, y = np.array(Z), f
            exc = {z.tobytes() for z in Z}
            batch = []
            for q in range(4):
                z = None
                if args.master == "gp":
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
                while z is None or z.tobytes() in exc:
                    z = A[b].copy()
                    k = rng.integers(1, 3)
                    z[rng.choice(n, k, False)] = rng.integers(0, m, k)
                z = np.asarray(z, int)
                batch.append(z)
                exc.add(z.tobytes())
            best = min(F)
            for z in batch:
                box(z)
            won[1] += min(F) < best - 1e-9 * abs(best)
            print("boxes", len(Z), round(min(F), 5), len(trace.seen), flush=True)
    except study.BudgetReachedError:
        pass
    before, n_before = trace.best[-1], len(trace.seen)
    trace.budget = args.budget
    with suppress(study.BudgetReachedError):
        polish(spec, trace.x_best.copy(), args.budget - n_before)
    write(
        args,
        name,
        trace,
        start_seed=args.start_seed,
        reserve=args.reserve,
        dist=args.dist,
        before_polish=before,
        designs_before_polish=n_before,
        released=len([r for r in log if r["kind"] == "release"]),
        released_designs=spent[0],
        won=[int(w) for w in won],
        solves=log,
    )


if __name__ == "__main__":
    main()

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
"""Run ``PROTOCOL3.md``: ``run_test3.py <file> <method>...``.

Methods: ``oriented`` (with the early stop of section 3) and ``oriented-full`` (without it),
``exact`` (the true directions, given), ``profile``, ``coordinate-<samples>``, the pilots
``fitted`` and ``gpseq`` along the axes, and ``multistart``, ``dirmin_paired`` and
``ipop_cmaes`` followed by the mode of SLSQP, ``:raw`` or ``:always``. The suffix ``-full``
also exists for ``profile`` and ``coordinate-<samples>``.

The runs in the file are not repeated, so that a stopped test resumes. Environment: ``SET``
(``dev`` for the used problems of section 3), ``SEEDS``, ``CLASS`` (such as ``AB``),
``LIMIT`` (seconds of a run, tried twice), ``J`` (runs at the same time).
"""

from __future__ import annotations

import contextlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from benchmarks.integrated import families
from benchmarks.integrated import unseen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "axes"))
BUDGET = 2500
LIMIT = int(os.environ.get("LIMIT", "1800"))
DEVELOPMENT = os.environ.get("SET") == "dev"
RULES = {"adapt": True, "shape": True, "probe": True, "gibbs": True, "finish": True}
ROTATED = ("shubert_rotated", "cosine_rotated", "gramacy_rotated", "fourier_rotated")
USED = [
    (p, n, s)
    for p, n, s in unseen.RUNS
    if p in (*unseen.CLASS_A, *unseen.CLASS_B) and p != "fourier_coupled"
]


def register(name: str, n: int, seed: int) -> float:
    """Register the problem and return the value to reach, minus infinity if unknown."""
    if DEVELOPMENT:
        unseen.register()
        if name.startswith("beam"):
            return -np.inf
        best = unseen.build(name, n).optimum
        return best + 1e-4 * max(1, abs(best))
    families.register(name, n, seed)
    best = families.build(name, n, seed).optimum
    return -np.inf if np.isnan(best) else best + families.tolerance(name, best)


def one(method: str, name: str, n: int, seed: int) -> None:
    """Run a method and print its history."""
    target = register(name, n, seed)
    if ":" in method:
        from benchmarks.integrated import scaled_slsqp  # noqa: PLC0415
        from benchmarks.integrated.run_test import run_one  # noqa: PLC0415

        baseline, mode = method.split(":")
        if mode != "raw":
            scaled_slsqp.install(mode)
        run_one(baseline, name, n, seed)
        return
    begin = time.time()
    if method in {"fitted", "gpseq"}:
        row = along_axes(method, name, n, seed, 0)
    else:
        row = along_directions(method, name, n, seed, target)
    row |= {"p": name, "n": n, "s": seed, "t": round(time.time() - begin, 1)}
    print("\nR " + json.dumps(row), flush=True)


def along_axes(pilot: str, name: str, n: int, seed: int, spent: int) -> dict:
    """Run a pilot of ``pilots.py`` with the calls left."""
    from benchmarks.integrated import algorithm  # noqa: PLC0415
    from benchmarks.integrated import pilots  # noqa: PLC0415

    problem = algorithm.Problem(name, n, BUDGET)
    problem.c = spent
    extra = pilots.run(pilot, problem, seed)
    return {"best": problem.best, "h": problem.h, "used": problem.c, **extra}


def along_directions(
    method: str, name: str, n: int, seed: int, target: float
) -> dict:
    """Run a method of ``oriented.py``, the cost of the directions included."""
    import oriented  # noqa: PLC0415
    import turning  # noqa: PLC0415
    from benchmarks.problems import PROBLEMS  # noqa: PLC0415

    f = PROBLEMS[name]
    problem = oriented.Problem(
        f.objective, f.gradient, f.lower_bound, f.upper_bound, n, budget=BUDGET
    )
    problem.target = target
    built = (unseen.build(name, n) if not name.startswith("beam") else None) if (
        DEVELOPMENT
    ) else families.build(name, n, seed)
    true = getattr(built, "rotation", None)
    early, number, found = not method.endswith("-full"), 0, True
    method = method.removesuffix("-full")
    if method == "exact":
        problem.coupling = 0.0
        problem.turn(true)
    else:
        w, number, problem.coupling = turning.hessians(problem, seed, early=early)
        found = w is not None
        problem.turn(np.eye(n) if w is None else w)
    spent = problem.c
    extra = {"number": number, "turning": spent, "structure": found}
    extra["turned"], extra["coupling"] = problem.turned, problem.coupling
    if true is not None:  # the least cosine between a true direction and the closest one
        unit = true / np.linalg.norm(true, axis=1)[:, None]
        extra["worst"] = float(np.abs(problem.W @ unit.T).max(0).min())
    if method == "oriented" and not found:
        return along_axes("fitted", name, n, seed, spent) | extra
    edges = oriented.even(n, 10)
    if method.startswith("coordinate-"):
        search = oriented.Search(problem, edges, seed=seed)
        x = problem.lo + (problem.hi - problem.lo) * np.random.default_rng(
            seed
        ).uniform(size=n)
        with contextlib.suppress(oriented.Stop):
            search.coordinate(x, int(method.removeprefix("coordinate-")))
    else:
        pilot = "profile" if method == "profile" else "fitted"
        rules = RULES if pilot == "fitted" else RULES | {"finish": False}
        search = oriented.run(pilot, problem, seed, edges, **rules)
        solves = [x[0] for x in search.log]
        extra |= {"boxes": len(search.Z), "descents": len(search.rel)}
        extra |= {"masters": len(solves), "stopped": sum(x == 1 for x in solves)}
        extra |= {"planes": [int(k) for k in search.cuts.m]}
    extra["out"] = problem.out
    return {"best": problem.best, "h": problem.h, "used": problem.c, **extra}


def main(out: Path, methods: list[str]) -> None:
    """Run what is missing from the file."""
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["v"], r["p"], r["n"], r["s"]) for r in rows}
    runs = USED if DEVELOPMENT else families.RUNS
    if "SEEDS" in os.environ:
        runs = [r for r in runs if str(r[2]) in os.environ["SEEDS"].split(",")]
    if "CLASS" in os.environ:
        names = [p for c in os.environ["CLASS"] for p in families.CLASSES[c]]
        runs = [r for r in runs if r[0] in names]
    todo = [(v, *r) for r in runs for v in methods if (v, *r) not in done]

    def launch(task: tuple) -> None:
        command = [sys.executable, "-W", "ignore", __file__, "one", *map(str, task)]
        v, name, n, seed = task
        row = {"v": v, "p": name, "n": n, "s": seed, "best": None, "h": []}
        row |= {"t": LIMIT, "used": 0, "failed": "time"}
        for _ in range(2):
            try:
                result = subprocess.run(  # noqa: S603
                    command, capture_output=True, text=True, timeout=LIMIT, check=False
                )
            except subprocess.TimeoutExpired:
                print("TIMEOUT", task, flush=True)
                continue
            lines = [x[2:] for x in result.stdout.splitlines() if x.startswith("R ")]
            if lines:
                row = json.loads(lines[0]) | {"v": v}
            else:
                print("FAILED", task, result.stderr[-800:], flush=True)
                row["failed"] = result.stderr[-300:]
            break
        with out.open("a") as file:
            file.write(json.dumps(row) + "\n")

    with ThreadPoolExecutor(int(os.environ.get("J", "4"))) as pool:
        list(pool.map(launch, todo))
    print("DONE", len(todo), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        main(Path(sys.argv[1]), sys.argv[2:])

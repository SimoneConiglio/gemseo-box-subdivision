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
# along with this program; if not, write to the Free Software Foundation.
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
"""Run and analyze the additional baselines (DIRMIN, TuRBO-1, GEKPLS-EGO).

Writes per-problem compact JSONL shards in ``benchmarks/shards/problems`` with
the exact same schema as :mod:`benchmarks.run_round4`, and computes paired
exact McNemar, Wilcoxon signed-rank (Holm-corrected), and data-profile area
comparisons against the published targets of ``docs/_static/round4.json``.
"""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import sys
import time
import types
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from numpy.random import default_rng
from scipy.stats import binomtest
from scipy.stats import wilcoxon


def median(values: Any) -> float:
    """Return the median of a sequence of numbers."""
    return float(np.median(list(values)))


REPO = Path(__file__).resolve().parent.parent
SHARDS = REPO / "benchmarks" / "shards" / "problems"
ROUND4_PATH = REPO / "docs" / "_static" / "round4.json"
OUT_PATH = REPO / "docs" / "_static" / "additional_baselines.json"

SEEDS_20 = (
    11,
    101,
    202,
    303,
    404,
    505,
    606,
    707,
    808,
    909,
    1010,
    1111,
    1212,
    1313,
    1414,
    1515,
    1616,
    1717,
    1818,
    1919,
)
PROBLEMS_10 = (
    "rastrigin",
    "ackley",
    "styblinski_tang",
    "griewank",
    "schwefel",
    "michalewicz",
    "levy",
    "lunacek",
    "rastrigin_rotated",
    "styblinski_tang_rotated",
)
SHIFTED_4 = (
    "rastrigin_shifted",
    "ackley_shifted",
    "styblinski_tang_shifted",
    "griewank_shifted",
)
TOLERANCE = 1e-4
N_BOOTSTRAP = 10_000


def _load_modules() -> tuple[Any, Any]:
    """Load problems and additional_baselines without requiring gemseo."""
    for mod_name in ("gemseo", "gemseo.core", "gemseo.core.discipline"):
        if mod_name not in sys.modules:
            sys.modules[mod_name] = types.ModuleType(mod_name)
    if not hasattr(sys.modules["gemseo.core.discipline"], "Discipline"):
        sys.modules["gemseo.core.discipline"].Discipline = object

    p_spec = importlib.util.spec_from_file_location(
        "_ab_problems", REPO / "benchmarks" / "problems.py"
    )
    p_mod = importlib.util.module_from_spec(p_spec)
    sys.modules["_ab_problems"] = p_mod
    p_spec.loader.exec_module(p_mod)

    a_spec = importlib.util.spec_from_file_location(
        "_ab_additional", REPO / "benchmarks" / "additional_baselines.py"
    )
    a_mod = importlib.util.module_from_spec(a_spec)
    sys.modules["_ab_additional"] = a_mod
    a_spec.loader.exec_module(a_mod)
    return p_mod, a_mod


def _compact_history(history: tuple[float, ...]) -> dict[str, Any]:
    changes = [
        [index, float(value)]
        for index, value in enumerate(history)
        if index == 0 or value != history[index - 1]
    ]
    return {"length": len(history), "changes": changes}


def _expand_history(history: Any) -> list[float]:
    if not isinstance(history, dict):
        return [float(v) for v in history]
    values: list[float] = []
    changes = history["changes"]
    for (index, value), following in zip(
        changes, [*changes[1:], [history["length"], None]], strict=True
    ):
        values.extend([float(value)] * (following[0] - index))
    return values


def _run_area(history: list[float], targets: list[float], budget: int) -> float:
    if not history:
        return 0.0
    if len(history) < budget:
        padded = history + [history[-1]] * (budget - len(history))
    else:
        padded = history[:budget]
    h = np.asarray(padded, dtype=float)
    t = np.asarray(targets, dtype=float)
    return float((h[:, None] <= t[None, :]).mean())


def _shard_path(dimension: int, method: str, problem: str) -> Path:
    return SHARDS / f"{dimension}-{method}-{problem}.jsonl"


def _done_seeds(dimension: int, method: str, problem: str) -> set[int]:
    path = _shard_path(dimension, method, problem)
    if not path.exists():
        return set()
    return {
        json.loads(line)["seed"]
        for line in path.read_text().splitlines()
        if line.strip()
    }


def _run_one(args: tuple[str, int, str, int, int]) -> dict[str, Any]:
    method, dimension, problem_name, seed, budget = args
    p_mod, a_mod = _load_modules()
    problem = p_mod.PROBLEMS[problem_name]

    t0 = time.perf_counter()
    c0 = time.process_time()
    if method == "dirmin":
        counter = a_mod.execute_dirmin(
            p_mod.Counter,
            problem,
            dimension,
            seed,
            budget,
            True,
            paired_no_center=False,
        )
    elif method == "dirmin_paired":
        counter = a_mod.execute_dirmin(
            p_mod.Counter, problem, dimension, seed, budget, True, paired_no_center=True
        )
    elif method == "turbo":
        counter = a_mod.execute_turbo(
            p_mod.Counter, problem, dimension, seed, budget, True
        )
    elif method == "gekpls":
        counter = a_mod.execute_gekpls_ego(
            p_mod.Counter, problem, dimension, seed, budget, True
        )
    else:
        msg = f"Unknown method: {method}"
        raise ValueError(msg)
    time_s = time.perf_counter() - t0
    cpu_s = time.process_time() - c0

    history = counter.history(dimension, adjoint=True)
    return {
        "method": method,
        "problem": problem_name,
        "dimension": dimension,
        "seed": seed,
        "best": float(counter.best),
        "n_objective": int(counter.n_objective),
        "n_gradient": int(counter.n_gradient),
        "cost_adjoint": int(counter.cost(dimension, adjoint=True)),
        "cost_finite_differences": int(counter.cost(dimension, adjoint=False)),
        "budget": int(budget),
        "history": _compact_history(history),
        "ends": [],
        "time_s": float(time_s),
        "cpu_s": float(cpu_s),
    }


def _collect_method(
    method: str,
    dimensions: tuple[int, ...],
    problems: tuple[str, ...],
    budget: int,
    max_workers: int = 4,
    deterministic: bool = False,
    max_runs: int | None = None,
) -> None:
    SHARDS.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    if deterministic:
        # Run once per (dim, problem) and duplicate across 20 seeds (like DIRECT).
        tasks = [
            (method, dim, prob, SEEDS_20[0], budget)
            for dim in dimensions
            for prob in problems
            if len(_done_seeds(dim, method, prob)) < len(SEEDS_20)
        ]
        if not tasks:
            print(f"[{method}] already complete.", flush=True)
            return
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            results = list(ex.map(_run_one, tasks))
        for rec in results:
            path = _shard_path(rec["dimension"], method, rec["problem"])
            done = _done_seeds(rec["dimension"], method, rec["problem"])
            with path.open("a", encoding="utf-8") as fh:
                for s in SEEDS_20:
                    if s not in done:
                        row = dict(rec, seed=s)
                        fh.write(json.dumps(row) + "\n")
        dt = time.perf_counter() - t_all
        print(
            f"[{method}] wrote {len(results)} deterministic groups in {dt:.1f}s",
            flush=True,
        )
        return

    tasks = [
        (method, dim, prob, seed, budget)
        for dim in dimensions
        for prob in problems
        for seed in SEEDS_20
        if seed not in _done_seeds(dim, method, prob)
    ]
    if not tasks:
        print(f"[{method}] already complete.", flush=True)
        return
    total_missing = len(tasks)
    if max_runs is not None and len(tasks) > max_runs:
        tasks = tasks[:max_runs]
    print(
        f"[{method}] running {len(tasks)}/{total_missing} runs ({max_workers} workers)",
        flush=True,
    )
    completed = 0
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        for rec in ex.map(_run_one, tasks):
            path = _shard_path(rec["dimension"], method, rec["problem"])
            with path.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec) + "\n")
            completed += 1
            if completed % 20 == 0 or completed == len(tasks):
                dt = time.perf_counter() - t_all
                print(
                    f"  [{method}] {completed}/{len(tasks)} done ({dt:.1f}s)",
                    flush=True,
                )


def _holm(p_values: list[float]) -> list[float]:
    order = sorted(range(len(p_values)), key=p_values.__getitem__)
    corrected = [0.0] * len(p_values)
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (len(p_values) - rank) * p_values[index]))
        corrected[index] = running
    return corrected


def _mcnemar(first: list[bool], second: list[bool]) -> tuple[int, int, float]:
    only_first = sum(a and not b for a, b in zip(first, second, strict=True))
    only_second = sum(b and not a for a, b in zip(first, second, strict=True))
    if only_first + only_second == 0:
        return 0, 0, 1.0
    return (
        only_first,
        only_second,
        float(binomtest(only_first, only_first + only_second).pvalue),
    )


def _signed_rank(first: list[float], second: list[float]) -> float:
    diffs = [a - b for a, b in zip(first, second, strict=True)]
    if all(abs(d) <= 1e-12 for d in diffs):
        return 1.0
    return float(wilcoxon(first, second, zero_method="zsplit").pvalue)


def analyze() -> None:
    """Compute exact summaries, Holm tests, bootstrap area CIs, and diagnostics."""
    p_mod, a_mod = _load_modules()
    r4 = json.loads(ROUND4_PATH.read_text(encoding="utf-8"))
    aborts_set = {tuple(a) for a in r4.get("aborts", [])}

    existing_by_dim = {
        5: (
            "density_10",
            "swept",
            "multistart",
            "multistart_10",
            "cmaes",
            "ipop_cmaes",
            "direct",
            "direct_global",
            "mlsl",
            "tunneling",
            "egobox",
        ),
        10: (
            "swept",
            "density_10",
            "multistart",
            "multistart_10",
            "cmaes",
            "ipop_cmaes",
            "direct",
            "direct_global",
            "mlsl",
            "tunneling",
        ),
        20: (
            "swept",
            "density_10",
            "multistart",
            "multistart_10",
            "cmaes",
            "ipop_cmaes",
            "direct",
            "direct_global",
            "mlsl",
            "tunneling",
        ),
    }
    added_by_dim = {
        5: ("dirmin", "dirmin_paired", "turbo", "gekpls"),
        10: ("dirmin", "dirmin_paired", "turbo", "gekpls"),
        20: ("dirmin", "dirmin_paired", "turbo"),
    }

    out: dict[str, Any] = {"seeds": list(SEEDS_20), "dimensions": {}, "diagnostics": {}}

    for dim in (5, 10, 20):
        dim_r4 = r4["dimensions"][str(dim)]
        targets = dim_r4["targets"]
        classes = dim_r4["classes"]
        ref = "density_10" if dim == 5 else "swept"
        all_methods = existing_by_dim[dim] + tuple(
            m
            for m in added_by_dim[dim]
            if all(
                _shard_path(dim, m, p).exists() and len(_done_seeds(dim, m, p)) == 20
                for p in PROBLEMS_10
            )
        )

        table: dict[tuple[str, str, int], dict[str, Any]] = {}
        times_by_method: dict[str, list[float]] = {m: [] for m in all_methods}

        for m in all_methods:
            for p in PROBLEMS_10:
                opt = p_mod.PROBLEMS[p].optimum(dim)
                budget = 500 if m == "egobox" else (200 if m == "gekpls" else 2500)
                path = _shard_path(dim, m, p)
                recs = {}
                if path.exists():
                    for line in path.read_text(encoding="utf-8").splitlines():
                        if line.strip():
                            rec = json.loads(line)
                            recs[rec["seed"]] = rec
                for s in SEEDS_20:
                    if (dim, m, p, s) in aborts_set or s not in recs:
                        table[m, p, s] = {
                            "gap": float("inf"),
                            "cost": budget,
                            "reached": False,
                            "area": 0.0,
                            "area_2500": 0.0,
                            "time_s": 0.0,
                        }
                    else:
                        rec = recs[s]
                        gap = float(rec["best"]) - opt
                        hist = _expand_history(rec["history"])
                        # Area over each method's own budget (matching round4.json).
                        eval_budget = (
                            500 if m == "egobox" else (200 if m == "gekpls" else 2500)
                        )
                        table[m, p, s] = {
                            "gap": gap,
                            "cost": int(rec["cost_adjoint"]),
                            "reached": gap <= TOLERANCE * max(1.0, abs(opt)),
                            "area": _run_area(hist, targets[p], eval_budget),
                            "area_2500": _run_area(hist, targets[p], 2500),
                            "time_s": float(rec.get("time_s", 0.0)),
                        }
                        times_by_method[m].append(float(rec.get("time_s", 0.0)))

        summary = {}
        for m in all_methods:
            summary[m] = {
                p: {
                    "reached": sum(table[m, p, s]["reached"] for s in SEEDS_20),
                    "median_gap": float(
                        median(table[m, p, s]["gap"] for s in SEEDS_20)
                    ),
                    "median_cost": float(
                        median(table[m, p, s]["cost"] for s in SEEDS_20)
                    ),
                    "area": float(np.mean([table[m, p, s]["area"] for s in SEEDS_20])),
                    "area_2500": float(
                        np.mean([table[m, p, s]["area_2500"] for s in SEEDS_20])
                    ),
                }
                for p in PROBLEMS_10
            }

        # Paired tests of reference vs main baselines (excluding diagnostic).
        main_others = tuple(
            m
            for m in all_methods
            if m not in (ref, "swept", "density_10", "dirmin_paired")
        )
        tests = []
        for other in main_others:
            for p in PROBLEMS_10:
                ours = [table[ref, p, s] for s in SEEDS_20]
                theirs = [table[other, p, s] for s in SEEDS_20]
                o1, o2, ps = _mcnemar(
                    [r["reached"] for r in ours], [r["reached"] for r in theirs]
                )
                tests.append({
                    "baseline": other,
                    "problem": p,
                    "reached": [
                        sum(r["reached"] for r in ours),
                        sum(r["reached"] for r in theirs),
                    ],
                    "median_gap": [
                        float(median(r["gap"] for r in ours)),
                        float(median(r["gap"] for r in theirs)),
                    ],
                    "only_method": o1,
                    "only_baseline": o2,
                    "p_success": ps,
                    "p_gap": _signed_rank(
                        [r["gap"] for r in ours], [r["gap"] for r in theirs]
                    ),
                })
        for key in ("p_success", "p_gap"):
            for test, corr in zip(tests, _holm([t[key] for t in tests]), strict=True):
                test[f"{key}_holm"] = corr

        # Also paired tests vs dirmin_paired separately (diagnostic)
        diag_tests = []
        if "dirmin_paired" in all_methods:
            for p in PROBLEMS_10:
                ours = [table[ref, p, s] for s in SEEDS_20]
                theirs = [table["dirmin_paired", p, s] for s in SEEDS_20]
                o1, o2, ps = _mcnemar(
                    [r["reached"] for r in ours], [r["reached"] for r in theirs]
                )
                diag_tests.append({
                    "baseline": "dirmin_paired",
                    "problem": p,
                    "reached": [
                        sum(r["reached"] for r in ours),
                        sum(r["reached"] for r in theirs),
                    ],
                    "only_method": o1,
                    "only_baseline": o2,
                    "p_success": ps,
                })

        # Bootstrap area comparison by class
        rng = default_rng(0)
        samples = rng.integers(0, len(SEEDS_20), size=(N_BOOTSTRAP, len(SEEDS_20)))
        area_methods = tuple(m for m in all_methods if m != ref)
        areas_by_class = {}
        for cname, members in classes.items():
            if not members:
                continue
            a_map = {
                m: np.array([
                    np.mean([table[m, p, s]["area"] for p in members]) for s in SEEDS_20
                ])
                for m in (ref, *area_methods)
            }
            c_list = []
            for other in area_methods:
                diff = a_map[ref] - a_map[other]
                boot = diff[samples].mean(axis=1)
                c_list.append({
                    "baseline": other,
                    "area_method": float(a_map[ref].mean()),
                    "area_baseline": float(a_map[other].mean()),
                    "difference": float(diff.mean()),
                    "ci95": [
                        float(np.percentile(boot, 2.5)),
                        float(np.percentile(boot, 97.5)),
                    ],
                })
            areas_by_class[cname] = c_list

        out["dimensions"][str(dim)] = {
            "reference": ref,
            "methods": list(all_methods),
            "median_time_s": {
                m: round(float(median(v)), 4) if v else 0.0
                for m, v in times_by_method.items()
            },
            "summary": summary,
            "tests": tests,
            "diag_tests_dirmin_paired": diag_tests,
            "areas": areas_by_class,
        }

    # DIRMIN center-artifact diagnostics: shifted bounds and mirrored Lunacek.
    lun = p_mod.PROBLEMS["lunacek"]
    lun_mirror = dataclasses.replace(
        lun, name="lunacek_mirror", lower_bound=-6.2, upper_bound=3.8
    )
    diag_problems = [*[p_mod.PROBLEMS[k] for k in SHIFTED_4], lun, lun_mirror]
    dirmin_diag = {}
    for dim in (5, 10, 20):
        dirmin_diag[str(dim)] = {}
        for prob in diag_problems:
            c = a_mod.execute_dirmin(
                p_mod.Counter, prob, dim, 11, 2500, True, paired_no_center=False
            )
            opt = prob.optimum(dim)
            gap = float(c.best - opt)
            dirmin_diag[str(dim)][prob.name] = {
                "center": round(0.5 * (prob.lower_bound + prob.upper_bound), 4),
                "best": float(c.best),
                "gap": gap,
                "reached": gap <= TOLERANCE * max(1.0, abs(opt)),
                "cost_adjoint": int(c.cost(dim, adjoint=True)),
            }
    out["diagnostics"]["dirmin_center_sensitivity"] = dirmin_diag

    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}", flush=True)


def main() -> None:
    """Run selected additional baselines and/or aggregate their statistics."""
    args = sys.argv[1:]
    max_runs: int | None = None
    if "--limit" in args:
        idx = args.index("--limit")
        max_runs = int(args[idx + 1])
        args = args[:idx] + args[idx + 2 :]
    cmd = args[0] if args else "all"
    if cmd in ("dirmin", "all"):
        _collect_method(
            "dirmin", (5, 10, 20), PROBLEMS_10, 2500, max_workers=4, deterministic=True
        )
        _collect_method(
            "dirmin_paired",
            (5, 10, 20),
            PROBLEMS_10,
            2500,
            max_workers=4,
            deterministic=False,
        )
    if cmd in ("turbo", "all"):
        dims = tuple(int(x) for x in args[1:]) if len(args) > 1 else (5, 10, 20)
        _collect_method(
            "turbo",
            dims,
            PROBLEMS_10,
            2500,
            max_workers=4,
            deterministic=False,
            max_runs=max_runs,
        )
    if cmd in ("gekpls", "all"):
        dims = tuple(int(x) for x in args[1:]) if len(args) > 1 else (5, 10)
        _collect_method(
            "gekpls",
            dims,
            PROBLEMS_10,
            200,
            max_workers=4,
            deterministic=False,
            max_runs=max_runs,
        )
    if cmd in ("analyze", "all"):
        analyze()


if __name__ == "__main__":
    main()

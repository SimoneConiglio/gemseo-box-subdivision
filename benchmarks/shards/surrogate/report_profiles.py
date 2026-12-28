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
"""Draw the data profiles of the surrogate master and compare the areas.

Usage, from the root: PYTHONPATH=src:. python
benchmarks/shards/surrogate/report_profiles.py [<directory of the manuscript>]
"""

# ruff: noqa
import glob
import json
import sys
from pathlib import Path

import numpy as np
from gemseo_benchmark.data_profiles.targets_generator import TargetsGenerator

from benchmarks.problems import PROBLEMS

HERE = "benchmarks/shards/surrogate/"
BUDGET, N_TARGETS, TOLERANCE = 2500, 20, 1e-4
SEEDS = (11, *range(101, 1920, 101))
OURS = {
    "10": "boxes, surrogate, 10 int.",
    "7": "boxes, surrogate, 7 int.",
    "13": "boxes, surrogate, 13 int.",
}
OTHERS = {
    "swept": "boxes, OA, two intervals",
    "dirmin": "DIRMIN",
    "dirmin_paired": "DIRMIN, no centre",
    "cmaes": "CMA-ES",
    "ipop_cmaes": "IPOP-CMA-ES",
    "multistart": "multistart, 50 starts",
    "multistart_10": "multistart, 10 starts",
    "mlsl": "MLSL",
    "tunneling": "tunneling",
    "turbo": "TuRBO-1",
    "direct_full": "DIRECT",
    "direct_global": "DIRECT, unbiased",
}
ORIGINAL = (
    "rastrigin",
    "ackley",
    "styblinski_tang",
    "griewank",
    "schwefel",
    "levy",
    "lunacek",
    "michalewicz",
    "rastrigin_rotated",
    "styblinski_tang_rotated",
)
SHIFTED = tuple(
    f"{p}_shifted" for p in ("rastrigin", "ackley", "griewank", "styblinski_tang")
)


def expand(history):
    """Return the best value after each evaluation of the budget."""
    if isinstance(history, list):
        history = np.minimum.accumulate(history[:BUDGET])
        return np.pad(history, (0, BUDGET - len(history)), mode="edge")
    out = np.empty(BUDGET)
    for index, value in history["changes"]:
        out[index:] = value
    return out


def read(pattern):
    for name in sorted(glob.glob(pattern)):
        yield from map(json.loads, Path(name).open())


def load(dimension, problems, folder):
    runs = {}
    for m in OURS:
        for r in read(f"{HERE}history-{m}-{dimension}-*.jsonl"):
            if r["problem"] in problems:
                assert (m, r["problem"], r["seed"]) not in runs
                runs[m, r["problem"], r["seed"]] = expand(r["history"])
    for m in OTHERS:
        for r in read(f"benchmarks/shards/{folder}/{dimension}-{m}-*.jsonl"):
            if r["problem"] in problems:
                runs[m, r["problem"], r["seed"]] = expand(r["history"])
    return runs


def check(dimension):
    """Compare the final values with those already published."""
    old = {}
    for m, files in {
        "10": (f"p3-{dimension}-*", f"s3-{dimension}"),
        "7": (f"density-7-{dimension}-*",),
        "13": (f"density-13-{dimension}-*",),
    }.items():
        for f in files:
            for r in read(f"{HERE}{f}.jsonl"):
                old[m, r["problem"], r["seed"]] = r["best"]
    n = different = 0
    for m in OURS:
        for r in read(f"{HERE}history-{m}-{dimension}-*.jsonl"):
            n += 1
            if old[m, r["problem"], r["seed"]] != r["best"]:
                different += 1
                print("DIFFERENT", m, r["problem"], r["seed"], r["best"])
    print(f"{dimension} variables: {n} runs again, {different} different final values")


def pooled_targets(runs, problem, dimension):
    """Return the targets of gemseo-benchmark from the histories of all the runs."""
    generator = TargetsGenerator()
    for (_, p, _), h in runs.items():
        if p == problem:
            generator.add_history(h.tolist())
    kwargs = {"best_target_tolerance": TOLERANCE}
    try:
        values = generator.compute_target_values(
            N_TARGETS,
            best_target_objective=PROBLEMS[problem].optimum(dimension),
            **kwargs,
        )
    except RuntimeError:
        values = generator.compute_target_values(N_TARGETS, **kwargs)
    return np.array(values.performance_measures, float)


def fixed_targets(problem, dimension):
    """Return targets which depend on no method."""
    p = PROBLEMS[problem]
    optimum = p.optimum(dimension)
    start = np.median([
        p.objective(
            np.random.default_rng(s).uniform(p.lower_bound, p.upper_bound, dimension)
        )
        - optimum
        for s in SEEDS
    ])
    return optimum + np.geomspace(start, TOLERANCE * max(1, abs(optimum)), N_TARGETS)


def ratios(runs, targets, methods, problems):
    """Return the fraction of the targets reached, by method, seed and evaluation."""
    out = {}
    for m in methods:
        total = np.zeros((len(SEEDS), BUDGET))
        for p in problems:
            for i, s in enumerate(SEEDS):
                if (m, p, s) in runs:
                    below = np.searchsorted(np.sort(targets[p]), runs[m, p, s])
                    total[i] += 1 - below / N_TARGETS
                else:
                    print("no run:", m, p, s)
        out[m] = total / len(problems)
    return out


tables = {}
profiles = {}
for d in (10, 20):
    check(d)
for ladder in ("pooled", "fixed"):
    for shifted, problems in ((False, ORIGINAL), (True, SHIFTED)):
        for d in (10, 20):
            runs = load(d, problems, "shifted" if shifted else "problems")
            targets = {
                p: pooled_targets(runs, p, d)
                if ladder == "pooled"
                else fixed_targets(p, d)
                for p in problems
            }
            r = ratios(runs, targets, (*OURS, *OTHERS), problems)
            profiles[ladder, shifted, d] = {m: v.mean(axis=0) for m, v in r.items()}
            areas = {m: v.mean(axis=1) for m, v in r.items()}
            samples = np.random.default_rng(0).integers(0, 20, (10_000, 20))
            print(
                f"==== {ladder} targets, {d} variables{', shifted' if shifted else ''}"
            )
            for m, name in {**OURS, **OTHERS}.items():
                curve = profiles[ladder, shifted, d][m]
                line = f"{name:27s} {areas[m].mean():.2f}  after 250, 500, 1000, 2500: "
                line += " ".join(f"{curve[k - 1]:.2f}" for k in (250, 500, 1000, 2500))
                for o in OURS:
                    if m not in OURS:
                        diff = areas[o] - areas[m]
                        low, high = np.percentile(
                            diff[samples].mean(axis=1), (2.5, 97.5)
                        )
                        sign = "+" if low > 0 else "-" if high < 0 else "0"
                        tables[ladder, shifted, d, m, o] = sign
                        line += f" | {o}: {diff.mean():+.2f} [{low:+.2f}, {high:+.2f}] {sign}"
                tables[ladder, shifted, d, m] = areas[m].mean()
                print(line)

if len(sys.argv) > 1:
    from matplotlib import pyplot as plt

    from benchmarks.figure_style import BLUE, GREEN, RED, WIDTH, YELLOW, save

    paper = Path(sys.argv[1])
    rows = []
    for m, name in {**OURS, **OTHERS}.items():
        cells = []
        for shifted in (False, True):
            for d in (10, 20):
                cells.append(f"{tables['pooled', shifted, d, m]:.2f}")
                if m in OURS:
                    cells.append("")
                else:
                    signs = [
                        tables["pooled", shifted, d, m, o] for o in ("7", "10", "13")
                    ]
                    cells.append("$" + "/".join(signs) + "$")
        rows.append(f"{name} & " + " & ".join(cells) + " \\\\")
    (paper / "tables" / "areas.tex").write_text("\n".join(rows) + "\n")

    styles = {
        "10": (BLUE, "-"),
        "7": (BLUE, "--"),
        "13": (BLUE, ":"),
        "swept": (RED, "-"),
        "dirmin": ("#7d4cc2", "-"),
        "cmaes": (YELLOW, "-"),
        "multistart": (GREEN, "-"),
    }
    figure, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.9), sharex=True, sharey=True)
    for row, shifted in zip(axes, (False, True)):
        for axis, d in zip(row, (10, 20)):
            for m, (color, line) in reversed(styles.items()):
                axis.plot(
                    np.arange(1, BUDGET + 1),
                    profiles["pooled", shifted, d][m],
                    line,
                    color=color,
                    label={**OURS, **OTHERS}[m].replace("int.", "intervals"),
                )
            axis.set_title(f"{'shifted' if shifted else 'original'} bounds, $n = {d}$")
            axis.set_xlim(0, BUDGET)
            axis.set_ylim(0, 1)
            axis.grid(color="0.9", linewidth=0.5)
            axis.spines[["top", "right"]].set_visible(False)
    figure.supxlabel("equivalent evaluations", fontsize=9, y=0.135)
    figure.supylabel("fraction of the targets reached", fontsize=9)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    figure.legend(
        handles[::-1], labels[::-1], loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0)
    )
    figure.tight_layout(rect=(0, 0.15, 1, 1))
    save(figure, paper / "figures" / "data_profiles_surrogate.pdf")

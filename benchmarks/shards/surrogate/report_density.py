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
"""Compare the surrogate master with the methods of the paper for 7, 10 and 13 intervals.

Usage, from the root: PYTHONPATH=src:. python
benchmarks/shards/surrogate/report_density.py [<directory of the LaTeX tables>]

The same tests as with ten intervals: Wilcoxon signed-rank tests paired by seed,
differences below 1e-6 being ties, Holm correction over the methods and functions.
"""

# ruff: noqa
import glob
import json
import sys
from pathlib import Path
from statistics import median

from scipy.stats import wilcoxon

from benchmarks.problems import PROBLEMS

HERE = "benchmarks/shards/surrogate/"
METHODS = {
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
    "gekpls": "GEKPLS-EGO",
    "local": "single local run",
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


def load(patterns, method=None):
    runs = {}
    for pattern in patterns:
        for name in glob.glob(pattern):
            for r in map(json.loads, Path(name).open()):
                key = (method or r["method"], r["problem"], r["seed"])
                assert key not in runs, key
                runs[key] = r["best"]
    return runs


def gap(problem, dimension, value):
    return value - PROBLEMS[problem].optimum(dimension)


def hit(problem, dimension, value):
    return gap(problem, dimension, value) <= 1e-4 * max(
        1, abs(PROBLEMS[problem].optimum(dimension))
    )


def compare(runs, new, others, problems):
    """Return the functions significantly better and worse than each method."""
    p_values, wins = {}, {}
    for m in others:
        for p in problems:
            seeds = [k[2] for k in runs if k[:2] == (new, p) and (m, p, k[2]) in runs]
            assert len(seeds) >= 19, (new, m, p, len(seeds))
            d = [runs[new, p, s] - runs[m, p, s] for s in seeds]
            d = [0 if abs(v) < 1e-6 else v for v in d]
            p_values[m, p] = wilcoxon(d).pvalue if any(d) else 1
            wins[m, p] = sum(v < 0 for v in d) - sum(v > 0 for v in d)
    order, level, corrected = sorted(p_values, key=p_values.get), 0, {}
    for i, k in enumerate(order):
        level = max(level, min(1, p_values[k] * (len(order) - i)))
        corrected[k] = level
    return {
        m: tuple(
            [p for p in problems if corrected[m, p] < 0.05 and wins[m, p] * sign > 0]
            for sign in (1, -1)
        )
        for m in others
    }


tables = Path(sys.argv[1]) if len(sys.argv) > 1 else None
summary = {}
for shifted, problems in ((False, ORIGINAL), (True, SHIFTED)):
    for d in (10, 20):
        folder = "shifted" if shifted else "problems"
        runs = {}
        for m in METHODS:
            runs |= load([f"benchmarks/shards/{folder}/{d}-{m}-*.jsonl"])
        runs = {k: v for k, v in runs.items() if k[0] in METHODS and k[1] in problems}
        others = [m for m in METHODS if any(k[0] == m for k in runs)]
        for m in (7, 10, 13):
            files = (
                [f"{HERE}s3-{d}.jsonl" if shifted else f"{HERE}p3-{d}-*.jsonl"]
                if m == 10
                else [f"{HERE}density-{m}-{d}-*.jsonl"]
            )
            new = load(files, m)
            runs |= {k: v for k, v in new.items() if k[1] in problems}
        count = {
            (m, p): sum(hit(p, d, v) for k, v in runs.items() if k[:2] == (m, p))
            for m in (7, 10, 13, *others)
            for p in problems
        }
        print(f"==== {d} variables{', shifted bounds' if shifted else ''}")
        print("reached".ljust(26), *[p[:11].rjust(12) for p in problems], "  total")
        for m in (10, 7, 13, *others):
            c = [count[m, p] for p in problems]
            print(str(m).ljust(26), *[str(v).rjust(12) for v in c], sum(c))
        print("median gap")
        for m in (10, 7, 13, *others):
            g = [
                median(gap(p, d, v) for k, v in runs.items() if k[:2] == (m, p))
                for p in problems
            ]
            print(str(m).ljust(26), *[f"{v:12.3g}" for v in g])
        for m in (10, 7, 13):
            tests = compare(runs, m, others, problems)
            summary[shifted, d, m] = (sum(count[m, p] for p in problems), tests)
            print(f"{m} intervals: functions better/worse")
            for o, (b, w) in tests.items():
                print(f"  {o:15s} {len(b)}/{len(w)}  worse on: {', '.join(w)}")
        if tables:
            tests = summary[shifted, d, 10][1]
            rows = []
            for m in (10, 7, 13, *others):
                c = [count[m, p] for p in problems]
                name = f"boxes, surrogate, {m} int." if m in (7, 10, 13) else METHODS[m]
                last = (
                    "" if m in (7, 10, 13) else "/".join(str(len(v)) for v in tests[m])
                )
                rows.append(
                    f"{name} & "
                    + " & ".join(map(str, c))
                    + f" & {sum(c)} & {last} \\\\"
                )
            stem = "global-shifted" if shifted else "global"
            (tables / f"{stem}-{d}.tex").write_text("\n".join(rows) + "\n")
if tables:
    rows = []
    keys = [(s, d, m) for s in (False, True) for d in (10, 20) for m in (7, 10, 13)]
    for o in METHODS:
        if o != "gekpls":
            cells = ["/".join(str(len(v)) for v in summary[k][1][o]) for k in keys]
            rows.append(f"{METHODS[o]} & " + " & ".join(cells) + " \\\\")
    (tables / "global-intervals.tex").write_text("\n".join(rows) + "\n")

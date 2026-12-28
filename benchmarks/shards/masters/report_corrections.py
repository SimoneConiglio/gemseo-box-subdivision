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

"""Print the comparison of the corrections of the outer approximation, following PROTOCOL.md.

Usage: report_corrections.py [dimension ...]
"""

# ruff: noqa
import glob, itertools, json, sys
import numpy as np
from scipy.stats import rankdata, wilcoxon

sys.path[:0] = ["src", "."]
from benchmarks.problems import PROBLEMS

MASTERS = ["oalsqfull", "oaselfull", "oafull", "randomtr", "gpfull"]


def optimum(p, d):
    q = PROBLEMS[p]
    return (
        float(q.minimum(d))
        if callable(getattr(q, "minimum", None))
        else float(q.optimum(d))
    )


for d in map(int, sys.argv[1:] or ["10"]):
    R = {}
    for f in glob.glob(
        f"benchmarks/shards/masters/corrections-{d}-*.jsonl"
    ) + glob.glob(f"benchmarks/shards/masters/full-{d}-*.jsonl"):
        for r in map(json.loads, open(f)):
            if r["mode"] in MASTERS:
                R[r["mode"], r["problem"], r["seed"]] = r
    cells = [k[1:] for k in R if k[0] == MASTERS[0]]
    assert all((m, *c) in R for m in MASTERS for c in cells)
    problems = list(dict.fromkeys(c[0] for c in cells))
    seeds = sorted({c[1] for c in cells})
    G = {(m, *c): R[(m, *c)]["best"] - optimum(c[0], d) for m in MASTERS for c in cells}
    ok = lambda k: G[k] <= 1e-4 * max(1, abs(optimum(k[1], d)))
    print(f"\n===== {d} variables, {len(cells)} cells, {len(seeds)} seeds")
    ranks = np.mean(
        [rankdata(np.round([max(G[(m, *c)], 0) for m in MASTERS], 6)) for c in cells], 0
    )
    for i, m in enumerate(MASTERS):
        K = [(m, *c) for c in cells]
        print(
            f"{m:10} rank {ranks[i]:.2f}  optima {sum(map(ok, K)):3}  time {np.median([R[k]['t'] for k in K]):4.0f}  before 2300: {sum(R[k]['cost'] < 2300 for k in K)}"
        )
    print(f"\n{'optima / median gap':24}" + "".join(f"{m:>15}" for m in MASTERS))
    for f in problems:
        print(
            f"{f:24}"
            + "".join(
                f"{sum(ok((m, f, s)) for s in seeds):>5}{np.median([G[m, f, s] for s in seeds]):10.3g}"
                for m in MASTERS
            )
        )
    print("\nfunctions significantly better / worse")
    for a, b in itertools.combinations(MASTERS, 2):
        p, s, w = [], [], [0, 0]
        for f in problems:
            x = np.array([G[a, f, k] - G[b, f, k] for k in seeds])
            x = np.where(abs(x) < 1e-6, 0, x)
            y = x[x != 0]
            w[0] += (y < 0).sum()
            w[1] += (y > 0).sum()
            p.append(wilcoxon(x).pvalue if len(y) else 1.0)
            s.append(np.sign((rankdata(abs(y)) * np.sign(y)).sum()) if len(y) else 0)
        adj, top = np.ones(len(p)), 0
        for i, k in enumerate(np.argsort(p)):
            top = max(top, min(1, p[k] * (len(p) - i)))
            adj[k] = top
        B = [f for i, f in enumerate(problems) if adj[i] < 0.05 and s[i] < 0]
        W = [f for i, f in enumerate(problems) if adj[i] < 0.05 and s[i] > 0]
        print(
            f"{a:10} vs {b:10} runs {w[0]:3}/{w[1]:3}  functions {len(B)}/{len(W)}   + {', '.join(B)}   - {', '.join(W)}"
        )

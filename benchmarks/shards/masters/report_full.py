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

"""Print the full comparison of the masters, following PROTOCOL.md.

With the argument ``smt``, the two masters of SMT are added; with ``bowls``, the two
variants of Bayesian optimization with local search.
"""

# ruff: noqa
import collections, glob, itertools, json, sys
import numpy as np
from scipy.stats import rankdata, wilcoxon

sys.path[:0] = ["src", "."]
from benchmarks.problems import PROBLEMS

MASTERS = ["rbfopt", "nomad", "gpfull", "oafull", "randomtr", "uniform"]
if "smt" in sys.argv[1:]:
    MASTERS[3:3] = ["smtint", "smtehh"]
if "bowls" in sys.argv[1:]:
    MASTERS[3:3] = ["bowls-own-conv", "bowls-iso-conv"]
TIE = 1e-6
UNTUNED = ("ackley", "griewank", "rastrigin")


def optimum(p, d):
    q = PROBLEMS[p]
    return (
        float(q.minimum(d))
        if callable(getattr(q, "minimum", None))
        else float(q.optimum(d))
    )


def compare(G, a, b, problems, seeds):
    """Return, per function, the sign of the significant differences (-1: a better) after Holm."""
    p, s = [], []
    for f in problems:
        x = np.array([
            G[a, f, k] - G[b, f, k] for k in seeds if (a, f, k) in G and (b, f, k) in G
        ])
        x = np.where(abs(x) < TIE, 0, x)
        p.append(wilcoxon(x).pvalue if np.count_nonzero(x) else 1.0)
        r = rankdata(abs(x[x != 0])) if np.count_nonzero(x) else np.array([0.0])
        s.append(np.sign((r * np.sign(x[x != 0])).sum()) if np.count_nonzero(x) else 0)
    order, adj, top = np.argsort(p), np.ones(len(p)), 0
    for i, k in enumerate(order):
        top = max(top, min(1, p[k] * (len(p) - i)))
        adj[k] = top
    return {f: (int(s[i]) if adj[i] < 0.05 else 0) for i, f in enumerate(problems)}


for d in (10, 20):
    rows = [
        json.loads(l)
        for f in sorted(glob.glob(f"benchmarks/shards/masters/*full-{d}-*.jsonl"))
        for l in open(f)
    ]
    rows = [r for r in rows if r["mode"] in MASTERS]
    R = {(r["mode"], r["problem"], r["seed"]): r for r in rows if "best" in r}
    problems = list(dict.fromkeys(r["problem"] for r in rows))
    seeds = sorted({k[2] for k in R})
    F = {p: optimum(p, d) for p in problems}
    G = {k: r["best"] - F[k[1]] for k, r in R.items()}
    ok = {k: g <= 1e-4 * max(1, abs(F[k[1]])) for k, g in G.items()}
    print(
        f"\n===== {d} variables: {len(rows)} rows, {len(R)} distinct runs, {len(seeds)} seeds, lowest gap {min(G.values()):.2g}"
    )
    ranks = collections.defaultdict(list)
    for f, s in itertools.product(problems, seeds):
        if all((m, f, s) in G for m in MASTERS):
            g = np.round([max(G[m, f, s], 0) for m in MASTERS], 6)
            for m, k in zip(MASTERS, rankdata(g)):
                ranks[m].append(k)
    print(f"{'master':10}{'rank':>6}{'optima':>8}{'boxes':>7}{'time':>6}{'<2300':>7}")
    for m in MASTERS:
        K = [k for k in R if k[0] == m]
        print(
            f"{m:10}{np.mean(ranks[m]):6.2f}{sum(ok[k] for k in K):4}/{len(K)}{np.nanmedian([R[k].get('boxes', np.nan) for k in K]):7.0f}{np.median([R[k]['t'] for k in K]):6.0f}{sum(R[k]['cost'] < 2300 for k in K):7}"
        )
    print(
        "optima on the functions not used for tuning",
        {m: sum(ok[k] for k in R if k[0] == m and k[1] in UNTUNED) for m in MASTERS},
    )
    print(f"\n{'optima / median gap':26}" + "".join(f"{m:>16}" for m in MASTERS))
    for f in problems:
        print(
            f"{f:26}"
            + "".join(
                f"{sum(ok[m, f, s] for s in seeds if (m, f, s) in G):>5} {np.median([G[m, f, s] for s in seeds if (m, f, s) in G]):10.3g}"
                for m in MASTERS
            )
        )
    print("\nsignificantly better / worse, functions of", len(problems))
    C = {}
    for a, b in itertools.combinations(MASTERS, 2):
        c = compare(G, a, b, problems, seeds)
        C[a, b] = c
        B = [f for f in problems if c[f] < 0]
        W = [f for f in problems if c[f] > 0]
        print(
            f"{a:9} vs {b:9}{len(B):3} /{len(W):3}   + {', '.join(B)}   - {', '.join(W)}"
        )
    print("\nquestion 1")
    for m in MASTERS[:-2]:
        n = [sum(v < 0 for v in C[m, b].values()) for b in ("randomtr", "uniform")]
        w = [sum(v > 0 for v in C[m, b].values()) for b in ("randomtr", "uniform")]
        both = sum(C[m, "randomtr"][f] < 0 and C[m, "uniform"][f] < 0 for f in problems)
        print(
            f"{m:10} better than both on {both}, worse than randomtr/uniform on {w}: {'YES' if both >= 7 and not any(w) else 'no'}"
        )

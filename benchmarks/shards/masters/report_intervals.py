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

"""Print the comparison with 7 and 13 intervals per variable, following PROTOCOL.md."""

# ruff: noqa
import glob, itertools, json, sys
import numpy as np
from scipy.stats import rankdata, wilcoxon

sys.path[:0] = ["src", "."]
from benchmarks.problems import PROBLEMS

MASTERS = ["gpfull", "rbfopt", "randomtr", "oafull"]
BOWLS = ["bowls-own-conv", "bowls-iso-conv"]
APART = ("rastrigin", "rastrigin_shifted", "lunacek")


def optimum(p, d):
    q = PROBLEMS[p]
    return (
        float(q.minimum(d))
        if callable(getattr(q, "minimum", None))
        else float(q.optimum(d))
    )


def compare(A, B, problems):
    p, s = [], []
    for f in problems:
        x = np.array([A[f, k] - B[f, k] for (g, k) in A if g == f and (f, k) in B])
        x = np.where(abs(x) < 1e-6, 0, x)
        y = x[x != 0]
        p.append(wilcoxon(x).pvalue if len(y) else 1.0)
        s.append(np.sign((rankdata(abs(y)) * np.sign(y)).sum()) if len(y) else 0)
    adj, top = np.ones(len(p)), 0
    for i, k in enumerate(np.argsort(p)):
        top = max(top, min(1, p[k] * (len(p) - i)))
        adj[k] = top
    better = [f for i, f in enumerate(problems) if adj[i] < 0.05 and s[i] < 0]
    worse = [f for i, f in enumerate(problems) if adj[i] < 0.05 and s[i] > 0]
    return better, worse


def show(name, c):
    print(
        f"{name:42}{len(c[0]):3} /{len(c[1]):3}   + {', '.join(c[0])}   - {', '.join(c[1])}"
    )


for d in (10, 20):
    G, T = {}, {}
    for m, pattern in (
        (7, f"intervals-7-{d}-*"),
        (10, f"full-{d}-*"),
        (13, f"intervals-13-{d}-*"),
        (0, f"bowls-full-{d}-*"),
    ):
        for f in glob.glob(f"benchmarks/shards/masters/{pattern}.jsonl"):
            for r in map(json.loads, open(f)):
                if r["mode"] in MASTERS + BOWLS:
                    assert r.get("intervals", 10) == (m or 10)
                    G.setdefault((r["mode"], m), {})[r["problem"], r["seed"]] = r[
                        "best"
                    ] - optimum(r["problem"], d)
                    T.setdefault((r["mode"], m), []).append(r["t"])
    problems = list(dict.fromkeys(p for p, _ in G["gpfull", 10]))
    ok = lambda f, g: g <= 1e-4 * max(1, abs(optimum(f, d)))
    print(
        f"\n===== {d} variables, runs",
        {k: len(v) for k, v in G.items()},
        "lowest gap",
        min(min(v.values()) for v in G.values()),
    )
    columns = [(a, m) for a in MASTERS for m in (7, 10, 13)] + [(b, 0) for b in BOWLS]
    print(
        f"{'optima / median gap':24}"
        + "".join(f"{a[:9]:>10}{m or '':>3} " for a, m in columns)
    )
    for f in problems:
        print(
            f"{f:24}"
            + "".join(
                f"{sum(ok(f, g) for (p, _), g in G[c].items() if p == f):>4}{np.median([g for (p, _), g in G[c].items() if p == f]):9.2g} "
                for c in columns
            )
        )
    print(
        f"{'optima of all':24}"
        + "".join(
            f"{sum(ok(f, g) for (f, _), g in G[c].items()):>4}{'':10}" for c in columns
        )
    )
    print(
        f"{'without the three apart':24}"
        + "".join(
            f"{sum(ok(f, g) for (f, _), g in G[c].items() if f not in APART):>4}{'':10}"
            for c in columns
        )
    )
    print(
        f"{'median time':24}"
        + "".join(f"{np.median(T[c]):>4.0f}{'':10}" for c in columns)
    )
    for m in (7, 10, 13):
        print(f"\n-- {m} intervals")
        R = [
            [
                max(G[(a, m if a in MASTERS else 0)].get(k, np.nan), 0)
                for a in MASTERS + BOWLS
            ]
            for k in G["gpfull", m]
        ]
        R = np.round([r for r in R if not np.isnan(r).any()], 6)
        print(
            "mean ranks",
            dict(
                zip(MASTERS + BOWLS, np.round(np.mean([rankdata(r) for r in R], 0), 2))
            ),
            len(R),
            "cells",
        )
        for b in BOWLS:
            show(f"gpfull vs {b}", compare(G["gpfull", m], G[b, 0], problems))
        for a, b in itertools.combinations(MASTERS, 2):
            show(f"{a} vs {b}", compare(G[a, m], G[b, m], problems))
        for b in BOWLS:
            show(f"rbfopt vs {b}", compare(G["rbfopt", m], G[b, 0], problems))
    print("\n-- each master against itself with 10 intervals")
    for a, m in itertools.product(MASTERS, (7, 13)):
        show(f"{a} {m} vs 10", compare(G[a, m], G[a, 10], problems))

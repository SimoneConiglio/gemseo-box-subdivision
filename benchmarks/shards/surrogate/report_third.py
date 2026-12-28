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

from __future__ import annotations

import glob
import json
import sys
from statistics import median

from scipy.stats import wilcoxon

sys.path.insert(0, ".")
import pathlib

from benchmarks.problems import PROBLEMS

O = sys.argv[1]
NEW, OLD = "gp_cut_3_2_10_10", "gp_cut_3_2"
M = [
    "swept",
    "cmaes",
    "ipop_cmaes",
    "turbo",
    "direct",
    "direct_global",
    "dirmin",
    "dirmin_paired",
    "mlsl",
    "multistart",
    "multistart_10",
    "tunneling",
    "gekpls",
    "local",
]


def load(pattern, D):
    for f in sorted(glob.glob(pattern)):
        for r in map(json.loads, pathlib.Path(f).open()):
            k = (
                r.get("mode", r.get("method")),
                r.get("dim", r.get("dimension")),
                r["problem"],
                r["seed"],
            )
            assert k not in D, k
            D[k] = r["best"]
            T.setdefault(k[:2], []).append(r.get("t", 0))
    return D


def holm(p):
    o = sorted(p, key=p.get)
    m = 0
    r = {}
    for i, k in enumerate(o):
        m = max(m, min(1, p[k] * (len(o) - i)))
        r[k] = m
    return r


def gap(k, v):
    return v - PROBLEMS[k[2]].optimum(k[1])


def hit(k, v):
    return gap(k, v) <= 1e-4 * max(1, abs(PROBLEMS[k[2]].optimum(k[1])))


def compare(D, a, b, d, p):
    ss = [k[3] for k in D if k[:3] == (a, d, p) and (b, d, p, k[3]) in D]
    df = [D[a, d, p, s] - D[b, d, p, s] for s in ss]
    df = [0 if abs(v) < 1e-6 else v for v in df]
    return (
        sum(v < 0 for v in df),
        sum(v > 0 for v in df),
        (wilcoxon(df).pvalue if any(df) else 1),
        len(ss),
    )


T = {}
C = load(O + "/c3-*.jsonl", {})
print(
    "CONFIRMATION",
    len(C),
    "runs",
    {k: f"{median(v):.0f}/{max(v):.0f}s" for k, v in T.items()},
)
for d in (10, 20):
    P = sorted({k[2] for k in C if k[1] == d})
    c = {p: compare(C, NEW, OLD, d, p) for p in P}
    h = holm({p: c[p][2] for p in P})
    print(
        f"== {d}D improved vs current {sum(v[0] for v in c.values())}/{sum(v[1] for v in c.values())} significantly better",
        sum(h[p] < 0.05 and c[p][0] > c[p][1] for p in P),
        "worse",
        sum(h[p] < 0.05 and c[p][0] < c[p][1] for p in P),
    )
    for p in P:

        def g(m):
            return [gap(k, v) for k, v in C.items() if k[:3] == (m, d, p)]

        def t(m):
            return sum(hit(k, v) for k, v in C.items() if k[:3] == (m, d, p))

        print(
            f"  {p:24s} n={c[p][3]} gap {median(g(NEW)):9.3g} {median(g(OLD)):9.3g}  {c[p][0]}/{c[p][1]} holm={h[p]:.4f} optimum {t(NEW)} vs {t(OLD)}"
        )
D = load(O + "/p3-*.jsonl", {})
load(O + "/paper-seeds-*.jsonl", D)
for m in M:
    for d in (10, 20):
        load(f"benchmarks/shards/problems/{d}-{m}-*.jsonl", D)
for d in (10, 20):
    P = sorted({k[2] for k in D if k[:2] == (NEW, d)})
    ms = [NEW, OLD] + [m for m in M if any(k[:2] == (m, d) for k in D)]
    print(f"==== PAPER {d}D, new runs", sum(k[:2] == (NEW, d) for k in D))
    print("optimum reached".ljust(24), *[m[-9:].rjust(9) for m in ms])
    for p in P:
        print(
            p.ljust(24),
            *[
                str(sum(hit(k, v) for k, v in D.items() if k[:3] == (m, d, p))).rjust(9)
                for m in ms
            ],
        )
    print(
        "TOTAL".ljust(24),
        *[
            str(sum(hit(k, v) for k, v in D.items() if k[:2] == (m, d))).rjust(9)
            for m in ms
        ],
    )
    print("median gap")
    for p in P:
        print(
            p.ljust(24),
            *[
                f"{median(gap(k, v) for k, v in D.items() if k[:3] == (m, d, p)):9.3g}"
                for m in ms
            ],
        )
    B = [m for m in ms if m not in (NEW, OLD)]
    c = {(m, p): compare(D, NEW, m, d, p) for m in B for p in P}
    h = holm({k: v[2] for k, v in c.items()})
    for m in B:
        b = [p for p in P if h[m, p] < 0.05 and c[m, p][0] > c[m, p][1]]
        w = [p for p in P if h[m, p] < 0.05 and c[m, p][0] < c[m, p][1]]
        print(
            f"  {m:15s} {sum(c[m, p][0] for p in P)}/{sum(c[m, p][1] for p in P)}  better {len(b)} worse {len(w)}: {', '.join(w)}"
        )

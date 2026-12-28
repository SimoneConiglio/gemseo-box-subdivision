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


def holm(p):
    o = sorted(p, key=p.get)
    m = 0
    r = {}
    for i, k in enumerate(o):
        m = max(m, min(1, p[k] * (len(o) - i)))
        r[k] = m
    return r


for d in (10, 20):
    D = {}
    for r in map(
        json.loads,
        pathlib.Path(f"benchmarks/shards/surrogate/paper-seeds-{d}.jsonl").open(),
    ):
        D["new", r["problem"], r["seed"]] = r["best"]
    for m in M:
        for f in glob.glob(f"benchmarks/shards/problems/{d}-{m}-*.jsonl"):
            for r in map(json.loads, pathlib.Path(f).open()):
                D[r["method"], r["problem"], r["seed"]] = r["best"]
    P = sorted({k[1] for k in D if k[0] == "new"})
    opt = {p: PROBLEMS[p].optimum(d) for p in P}

    def hit(m, p, s):
        return D[m, p, s] - opt[p] <= 1e-4 * max(1, abs(opt[p]))

    print(f"==== {d}D runs new", sum(k[0] == "new" for k in D))
    ms = ["new"] + [m for m in M if any(k[0] == m for k in D)]
    print("optimum reached /20".ljust(26), *[m[:9].rjust(9) for m in ms])
    for p in P:
        print(
            p.ljust(26),
            *[
                str(sum(hit(m, p, k[2]) for k in D if k[:2] == (m, p))).rjust(9)
                for m in ms
            ],
        )
    print("median gap")
    for p in P:
        print(
            p.ljust(26),
            *[
                f"{median([v for k, v in D.items() if k[:2] == (m, p)]) - opt[p]:9.3g}"
                for m in ms
            ],
        )
    pv = {}
    wl = {}
    pm = {}
    for m in ms[1:]:
        for p in P:
            ss = [k[2] for k in D if k[:2] == ("new", p) and (m, p, k[2]) in D]
            df = [D["new", p, s] - D[m, p, s] for s in ss]
            df = [0 if abs(v) < 1e-6 else v for v in df]
            pv[m, p] = wilcoxon(df).pvalue if any(df) else 1
            wl[m, p] = (sum(v < 0 for v in df), sum(v > 0 for v in df))
    h = holm(pv)
    print("value: wins/losses, functions significantly better | worse (Holm over all)")
    for m in ms[1:]:
        b = [p for p in P if h[m, p] < 0.05 and wl[m, p][0] > wl[m, p][1]]
        w = [p for p in P if h[m, p] < 0.05 and wl[m, p][0] < wl[m, p][1]]
        print(
            f"{m:15s} {sum(wl[m, p][0] for p in P)}/{sum(wl[m, p][1] for p in P)}  {len(b)} | {len(w)}  worse on: {', '.join(w)}"
        )
    r = []
    for m in ms:
        r.append((sum(hit(*k) for k in D if k[0] == m), m))
    print("total optimum reached /200", sorted(r, reverse=True))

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
"""Apply the rules of PROTOCOL.md to the runs of the confirmation."""

# ruff: noqa
import collections
import glob
import json
import sys

import numpy as np
from scipy.stats import wilcoxon

from benchmarks.problems import PROBLEMS
from benchmarks.release.bench import OUT
from benchmarks.release.bench import P
from benchmarks.structure.compare_beam import screened

NEW = sys.argv[1] if len(sys.argv) > 1 else "gp,share=.5,dist=.25,ad=1"
D = collections.defaultdict(dict)
for r in map(json.loads, OUT.open()):
    D[r["variant"], r["problem"], r["dim"]][r["seed"]] = r["best"]
V = list(dict.fromkeys(k[0] for k in D))
beam = lambda p: p.startswith("beam")
known = screened()
for d in (10, 20):
    for f in glob.glob(f"benchmarks/structure/beam/*-{d}.jsonl"):
        for r in map(json.loads, open(f)):
            known[r["problem"], d] = min(known.get((r["problem"], d), 9), r["best"])
for (v, p, d), x in D.items():
    if beam(p):
        known[p, d] = min(known[p, d], *x.values())


def hits(v, p, d):
    x = np.array(list(D[v, p, d].values()))
    if beam(p):
        return int((np.exp(x - known[p, d]) < 1.01).sum())
    o = PROBLEMS[p].optimum(d)
    return int((x - o <= 1e-4 * max(1, abs(o))).sum())


def holm(p):
    o, q, m = np.argsort(p), np.empty(len(p)), 0
    for i, k in enumerate(o):
        m = max(m, min(1, (len(p) - i) * p[k]))
        q[k] = m
    return q


def pvalue(a, b):
    """Two-sided p-value and direction (negative: the frozen algorithm is better)."""
    e = a - b
    e = np.where(abs(e) < 1e-6, 0, e)
    if not e.any():
        return 1.0, 0
    e = e[e != 0]
    r = wilcoxon(e, method="exact" if len(set(abs(e))) == len(e) else "approx")
    ranks = np.argsort(np.argsort(abs(e))) + 1
    return r.pvalue, np.sign((ranks * np.sign(e)).sum())


for family, probs in (
    ("analytic", [q for q in P if not beam(q[0])]),
    ("beam", [q for q in P if beam(q[0])]),
):
    print(f"\n== {family}: hits of the optimum, runs, better/worse for the new algorithm")
    print(f"{NEW:38s}", sum(hits(NEW, *q) for q in probs), sum(len(D[(NEW, *q)]) for q in probs))
    for v in V:
        if v == NEW:
            continue
        ps, sg, n = [], [], 0
        for q in probs:
            s = sorted(D[(NEW, *q)].keys() & D[(v, *q)].keys())
            n += len(s)
            p, g = pvalue(
                np.array([D[(NEW, *q)][i] for i in s]), np.array([D[(v, *q)][i] for i in s])
            )
            ps.append(p), sg.append(g)
        h, sg = holm(np.array(ps)), np.array(sg)
        name = lambda m: " ".join(f"{p}-{d}" for (p, d), x in zip(probs, m) if x)
        w, l = (h < 0.05) & (sg < 0), (h < 0.05) & (sg > 0)
        print(f"{v:38s} {sum(hits(v, *q) for q in probs):4d} {n:4d}  {w.sum():2d}/{l.sum():2d}   worse on: {name(l)}")
        if beam(probs[0][0]):
            print(" " * 40, "better on:", name(w))

print("\n== hits by problem"), print(" " * 28 + " ".join(f"{v[-12:]:>12s}" for v in V))
for q in P:
    print(f"{q[0]:24s}{q[1]:3d} " + " ".join(f"{hits(v, *q):12d}" for v in V))

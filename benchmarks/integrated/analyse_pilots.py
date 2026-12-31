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
"""Analyse ``PILOTS.md``: ``analyse_pilots.py <pilot runs> <other runs, for the best values>...``."""
# ruff: noqa

import collections
import json
import sys

import numpy as np

from benchmarks.integrated import unseen
from benchmarks.integrated.analyse_test2 import CLASSES, measure

files = [[json.loads(x) for x in open(f)] for f in sys.argv[1:]]
known = {}
for r in sum(files, []):
    k = r["p"], r["n"]
    if k not in known:
        o = float("nan") if k[0].startswith("beam") else unseen.build(*k).optimum
        known[k] = (o, np.isnan(o))
    if known[k][1] and r["best"] is not None:
        known[k] = (np.fmin(known[k][0], r["best"]), True)
S = collections.defaultdict(dict)
for r in files[0]:
    S[r["v"][6:-4]][r["p"], r["n"], r["s"]] = measure(r, known[r["p"], r["n"]][0])
rng = np.random.default_rng(0)
level = 100 * 0.05 / 12 / 2
for label, names in CLASSES.items():
    keys = [(p, n, s) for p, n, s in unseen.RUNS if p in names]
    print(f"\nCLASS {label}, {len(keys)} runs: area, solved, calls | fitted minus pilot: area, solved")
    rows = []
    for v, q in S.items():
        have = [k for k in keys if k in q and k in S["fitted"]]
        if not have:
            continue
        d = np.array([
            np.mean([np.subtract(S["fitted"][k], q[k])[:2] for k in have if k[0] == p], axis=0)
            for p in names
            if any(k[0] == p for k in have)
        ])
        b = d[rng.integers(len(d), size=(20000, len(d)))].mean(1)
        lo, hi = np.percentile(b, [level, 100 - level], axis=0)
        rows.append((np.mean([q[k] for k in have], axis=0), v, len(have), d.mean(0), lo, hi))
    for m, v, n, d, lo, hi in sorted(rows, key=lambda r: -r[0][0]):
        print(
            f"  {v:13s}{n:4d} {m[0]:6.1f}{m[1]:7.1f}{m[2]:7.0f} | "
            + "  ".join(f"{d[i]:+6.1f} [{lo[i]:+.1f}, {hi[i]:+.1f}]" for i in (0, 1))
        )

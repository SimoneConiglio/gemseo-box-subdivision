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
import pathlib
from statistics import median

from scipy.stats import wilcoxon

D = {}
T = {}
for f in glob.glob("benchmarks/shards/surrogate/c2-*.jsonl"):
    for r in map(json.loads, pathlib.Path(f).open()):
        k = (r["mode"], r["dim"], r["problem"], r["seed"])
        assert k not in D, k
        D[k] = r["best"]
        T.setdefault((r["mode"], r["dim"]), []).append(r["t"])
print(len(D), "runs", {k: (len(v), median(v), max(v)) for k, v in sorted(T.items())})
for d in (10, 20):
    for a, b in (
        ("gp_cut_3_2", "random"),
        ("gp_cut_3_2", "two"),
        ("gp_cut_3_2", "gp_all_3_2"),
        ("two", "random"),
    ):
        P = {}
        W = L = 0
        for p in sorted({k[2] for k in D if k[1] == d}):
            ss = [k[3] for k in D if k[:3] == (a, d, p) and (b, d, p, k[3]) in D]
            x = [D[a, d, p, s] for s in ss]
            y = [D[b, d, p, s] for s in ss]
            df = [0 if abs(u - v) < 1e-6 else u - v for u, v in zip(x, y, strict=False)]
            w = sum(v < 0 for v in df)
            l = sum(v > 0 for v in df)
            W += w
            L += l
            P[p] = (
                len(ss),
                median(x),
                median(y),
                w,
                l,
                wilcoxon(df).pvalue if any(df) else 1,
            )
        m = 0
        sig = [0, 0]
        out = []
        for i, p in enumerate(sorted(P, key=lambda p: P[p][5])):
            n, x, y, w, l, pv = P[p]
            m = max(m, min(1, pv * (len(P) - i)))
            if m < 0.05:
                sig[0 if w > l else 1] += 1
            out.append(f"  {p:24s} n={n} {x:10.3f} {y:10.3f} {w}/{l} holm={m:.4f}")
        print(
            f"== {d}D {a} vs {b}: {W}/{L}  significantly better {sig[0]} worse {sig[1]}"
        )
        print("\n".join(out))

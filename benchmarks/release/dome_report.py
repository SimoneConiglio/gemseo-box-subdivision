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
"""Report the comparison on the domes, as written in PROTOCOL.md.

Usage: python -m benchmarks.release.dome_report [<reference variant>]
"""

# ruff: noqa
import collections
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

D = Path(__file__).parent
CASES = ("dome_4", "dome_2m", "dome_2", "dome_1")
NEW = sys.argv[1] if len(sys.argv) > 1 else "gp,frac=125"
R = collections.defaultdict(dict)
for r in map(json.loads, (D / "dome-confirmation.jsonl").open()):
    R[r["variant"], r["case"]][r["seed"]] = r
V = list(dict.fromkeys(k[0] for k in R))
known = {}
for c in CASES:
    x = [r["best"] for v in V for r in R[v, c].values() if r["violation"] <= 1e-6]
    for l in (D.parent / "structure" / "screening" / f"{c}.jsonl").open():
        r = json.loads(l)
        if r.get("violation", r.get("g", 1)) <= 1e-6:
            x.append(r["mass"])
    known[c] = min(x)
b = lambda v, c: np.array([R[v, c][s]["best"] for s in sorted(R[v, c])])


def pvalue(e):
    e = e[abs(e) >= 1e-3]
    if not len(e):
        return 1.0
    exact = len(set(abs(e))) == len(e)
    return wilcoxon(e, method="exact" if exact else "approx").pvalue


for c in CASES:
    print(f"\n{c}, lightest known {known[c]:.3f} kg")
    print(f"{'':22s} runs infeasible  best  median   worst  within 0.1 % / 1 %  seconds")
    for v in V:
        x = b(v, c)
        bad = sum(r["violation"] > 1e-6 for r in R[v, c].values())
        t = np.mean([r["t"] for r in R[v, c].values()])
        print(
            f"{v:22s} {len(x):4d} {bad:6d} {x.min():9.2f} {np.median(x):8.2f} {x.max():7.2f}"
            f" {(x < 1.001 * known[c]).sum():8d} {(x < 1.01 * known[c]).sum():8d} {t:9.0f}"
        )
print(f"\n{NEW} against: better/worse/ties by seed, p of Holm over the domes")
for v in V:
    if v == NEW:
        continue
    E = [b(NEW, c) - b(v, c) for c in CASES]
    p = np.array([pvalue(e) for e in E])
    h, m = np.empty(4), 0
    for i, k in enumerate(np.argsort(p)):
        h[k] = m = max(m, min(1, (4 - i) * p[k]))
    print(
        f"{v:22s}",
        "  ".join(
            f"{c}: {(e < -1e-3).sum()}/{(e > 1e-3).sum()}/{(abs(e) <= 1e-3).sum()} {q:.3f}{'*' if q < 0.05 else ' '}"
            for c, e, q in zip(CASES, E, h)
        ),
    )

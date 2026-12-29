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
"""Rank the trust regions of the surrogate master on the tuning runs."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

HERE = Path(__file__).parent
CANDIDATES = [f"gp_{region}_3_2_10_10" for region in ("cut", "tr", "wide", "mix")]
MODES = [*CANDIDATES, "random_box_0_2_10_10"]

best = {}
for dim in (10, 20):
    for line in (HERE / f"region-tuning-{dim}.jsonl").read_text().splitlines():
        r = json.loads(line)
        best[r["mode"], r["dim"], r["problem"], r["seed"]] = r["best"]
cases = sorted({key[1:] for key in best})
values = np.array([[best[(mode, *case)] for mode in MODES] for case in cases])
print(len(cases), "cases of", len(MODES), "runs")


def ranks(table: np.ndarray) -> np.ndarray:
    """Return the ranks per case, values within 1e-6 of the best being equal."""
    low = table.min(1, keepdims=True)
    table = np.where(table - low < 1e-6, low, table)
    return np.array([rankdata(row) for row in table])


order = ranks(values[:, :4])
print("\nmean rank of the candidates: 10 variables, 20 variables, both")
for i, mode in enumerate(CANDIDATES):
    per_dim = [order[[c[0] == d for c in cases], i].mean() for d in (10, 20)]
    print(f"{mode:24s}{per_dim[0]:6.2f}{per_dim[1]:6.2f}{order[:, i].mean():6.2f}")
print("chosen:", CANDIDATES[int(np.argmin(order.mean(0)))])

for j, name in ((4, "the control"), (0, "gp_cut")):
    print(f"\nwins and losses against {name}, 10 and 20 variables")
    for i, mode in enumerate(MODES):
        if i != j:
            gap = values[:, i] - values[:, j]
            text = [
                f"{(gap[k] < -1e-6).sum():3d}/{(gap[k] > 1e-6).sum():<3d}"
                for k in ([c[0] == d for c in cases] for d in (10, 20))
            ]
            print(f"{mode:24s}", *text)

print("\nmedian final value")
print(f"{'':28s}", *(f"{m.rsplit('_', 4)[0]:>12s}" for m in MODES))
for dim, problem in sorted({c[:2] for c in cases}):
    rows = values[[c[:2] == (dim, problem) for c in cases]]
    print(f"{dim} {problem:25s}", *(f"{v:12.4f}" for v in np.median(rows, 0)))

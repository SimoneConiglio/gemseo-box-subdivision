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
"""Compare the deterministic and random covers of the surrogate master."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

HERE = Path(__file__).parent
SEEDS = range(7021, 7025)


def read(name: str, mode: str) -> dict:
    """Return the final values of a mode per function and seed."""
    records = map(json.loads, (HERE / name).read_text().splitlines())
    return {(r["problem"], r["seed"]): r["best"] for r in records if r["mode"] == mode}


for dim in (10, 20):
    rule = read(f"region-tuning-{dim}.jsonl", "gp_cut_3_2_10_10")
    drawn = read(f"covers-{dim}.jsonl", "gp_cut_3_2r_10_10")
    gaps = []
    for problem in sorted({key[0] for key in rule}):
        a = np.array([rule[problem, s] for s in SEEDS])
        b = np.array([drawn[problem, s] for s in SEEDS])
        gap = np.where(abs(b - a) < 1e-6, 0.0, b - a)
        extent = max(a.max(), b.max()) - min(a.min(), b.min())
        gaps.extend(gap / max(extent, 1e-6))
        print(dim, f"{problem:25s}", "rule", a.round(3), "random", b.round(3))
    gaps = np.array(gaps)
    better, worse = (gaps < 0).sum(), (gaps > 0).sum()
    p_value = wilcoxon(gaps).pvalue
    print(
        f"{dim} variables, {len(gaps)} pairs: random covers better {better}, "
        f"worse {worse}, p = {p_value:.2f}\n"
    )

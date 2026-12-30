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
"""Apply the criterion of the protocol to the domes with less symmetry."""

# ruff: noqa
import json
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear

from benchmarks.structure.screen_truss import CASES
from benchmarks.structure.screen_truss import FEASIBLE
from benchmarks.structure.screen_truss import descend

HERE = Path(__file__).parent / "screening"
known = []
for case in ("truss_52_diagonal", "dome_4", "dome_2m", "dome_2", "dome_1"):
    t = CASES[case]()
    runs = [json.loads(l) for l in (HERE / f"{case}.jsonl").open()]
    mass = np.array([r["mass"] if r["violation"] < FEASIBLE else np.inf for r in runs])
    first, best = mass.min(), mass.min()
    x = np.array(runs[int(mass.argmin())]["x"])
    for nodes, bars in known:
        a = [(bars[t.group == k][0] - 1e-4) / 9e-4 for k in range(t.n_a)]
        s = lsq_linear(t.shape.reshape(63, -1), (nodes - t.nodes).ravel(), (0, 1)).x
        m, g, _, y = descend(t, np.clip(np.r_[s, a], 0, 1))
        if g < FEASIBLE and m < best:
            best, x = m, y
    known.append((
        t.nodes + t.shape @ x[: t.n_s],
        (t.area_low + t.area_width * x[t.n_s :])[t.group],
    ))
    good = mass[np.isfinite(mass)]
    calls = np.mean([r["calls"] for r in runs])
    rng = np.random.default_rng(0)
    gaps = [
        np.median([mass[rng.integers(0, 200, k)].min() for _ in range(2000)]) / best - 1
        for k in (10, 50)
    ]
    print(
        f"{case} n={t.n} feasible={good.size} best of starts={first:.3f} best={best:.3f}"
        f" median gap: feasible {np.median(good) / best - 1:.1%}, all {np.median(mass) / best - 1:.1%}"
        f" | within 0.1%: {np.mean(mass < 1.001 * best):.1%} 1%: {np.mean(mass < 1.01 * best):.1%}"
        f" | distinct={len(set(np.round(good, 1)))} calls={calls:.0f}"
        f" | expected gap of 10 and 50 descents: {gaps[0]:.1%} {gaps[1]:.1%}"
        f" | quantiles {np.quantile(good, [0, 0.1, 0.25, 0.5, 0.75, 0.9]).round(1)}"
    )

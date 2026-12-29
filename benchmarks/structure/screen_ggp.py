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
"""Local optima of the GGP problems: MMA from random poses of the bars.

Usage, from the GGP repository:
    python screen_ggp.py <preset> <first start> <last start> <iterations> <out.jsonl>
"""

# ruff: noqa: ANN001
from __future__ import annotations

import json
import sys
from pathlib import Path

import fast_mma
import ggp_study as study
import numpy as np
from gemseo import create_design_space
from gemseo import create_scenario

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "cantilever")]

preset, first, last, max_iter, out = sys.argv[1:]
sc2d = study.sc2d
study.select_preset(sc2d, preset)
fast_mma.install()
trace = study.Trace(10**9)
trace.install()
spec = sc2d.load_spec()
geometry, physics, x_init, _ = sc2d.build_disciplines(spec)
sc2d._History(geometry, physics)
options = {
    **dict(spec.solver.options),
    "algo_name": spec.solver.algorithm,
    "max_iter": int(max_iter),
}
for start in range(int(first), int(last)):
    x0 = x_init.copy()
    rng = np.random.default_rng(start)
    for slot in (0, 1, 4):
        x0[slot :: sc2d.VPC] = rng.uniform(size=x0[slot :: sc2d.VPC].size)
    space = create_design_space()
    space.add_variable("x_vars", x0.size, "float", 0.0, 1.0, x0)
    scenario = create_scenario(
        [geometry, physics], "compliance", space, formulation_name="MDF"
    )
    scenario.add_constraint("volume", constraint_type="ineq", positive=False)
    trace.seen, trace.best, trace.x_best = set(), [], None
    scenario.execute(**options)
    value = float(np.exp(trace.best[-1]) - 1)
    half = float(np.exp(trace.best[len(trace.best) // 2]) - 1)
    record = {"start": start, "C": value, "half": half, "designs": len(trace.best)}
    with Path(out).open("a") as stream:
        stream.write(json.dumps({"preset": preset, **record}) + "\n")
    print("START", record, flush=True)

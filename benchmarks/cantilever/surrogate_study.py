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
"""Run the surrogate master on the short cantilever, with the budget of the paper.

Same problem, first box, probes and budget as ``box_low`` of ``ggp_study.py``. The
master is replaced by that of :mod:`benchmarks.surrogate_master`, or by a random
box of the trust region, from the same covering boxes. The last designs of the
budget go to MMA over the whole design space from the best feasible design.

Usage, from the GGP repository:
    python surrogate_study.py <surrogate|random> --cap <iterations of a box>
        --reserve <designs of the final MMA> [--seed <seed of random>]
        [--design-seed <seed of the covering boxes>] [--probes <boxes per iteration>]
        --cache <file> --out <directory>
"""

# ruff: noqa
import argparse
import json
import sys
import time
from contextlib import nullcontext, suppress
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_mma
import ggp_study as study
from benchmarks import surrogate_master, variants

sc2d = study.sc2d


def random_covering_boxes(start, m, covers, seed):
    """Return the starting box and random boxes covering every interval.

    As ``surrogate_master.covering_boxes``, but the order of the intervals of each
    variable in each cover is a random permutation.
    """
    generator = np.random.default_rng(seed)
    boxes = []
    for cover in range(covers):
        rank = np.argsort(generator.random((m, len(start))), axis=0)
        boxes.append((start + rank - (0 if cover else rank[0])) % m)
    boxes = np.concatenate(boxes)
    _, first = np.unique(boxes, axis=0, return_index=True)
    return boxes[np.sort(first)]


def polish(spec, x0, cap):
    """Run MMA over the whole design space from a design."""
    from gemseo import create_design_space, create_scenario

    geometry, physics, _, _ = sc2d.build_disciplines(spec)
    sc2d._History(geometry, physics)
    space = create_design_space()
    space.add_variable(
        "x_vars", size=x0.size, lower_bound=0.0, upper_bound=1.0, value=x0
    )
    scenario = create_scenario(
        [geometry, physics],
        objective_name="compliance",
        design_space=space,
        formulation_name="MDF",
    )
    scenario.add_constraint("volume", constraint_type="ineq", positive=False, value=0.0)
    scenario.execute(**{
        **dict(spec.solver.options),
        "algo_name": spec.solver.algorithm,
        "max_iter": cap,
    })


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("master", choices=("surrogate", "random"))
    parser.add_argument("--cap", type=int, required=True)
    parser.add_argument("--reserve", type=int, default=1080)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--design-seed", type=int)
    parser.add_argument("--probes", type=int, default=study.PROBES)
    parser.add_argument("--budget", type=int, default=study.BUDGET)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    name = f"{args.master}_{args.cap}" + (
        f"_{args.seed}" if args.master == "random" else ""
    )
    if args.design_seed is not None:
        name = f"{args.master}_{args.cap}_design_{args.design_seed}"
    if args.probes != study.PROBES:
        name += f"_probes_{args.probes}"

    study.MAX_ITER = args.cap
    study.PROBES = args.probes
    sc2d.select_preset(study.PRESET) if hasattr(
        sc2d, "select_preset"
    ) else study.select_preset(sc2d, study.PRESET)
    trace = study.Trace(args.budget - args.reserve, args.cache)
    trace.install()
    fast_mma.install(args.cache and args.cache.with_suffix(".mma"))
    spec = sc2d.load_spec()

    # Two covers, as on the analytic problems.
    if args.design_seed is not None:
        surrogate_master.covering_boxes = lambda start, m, covers: (
            random_covering_boxes(start, m, covers, args.design_seed)
        )
    surrogate_master.install_design(2)
    master = nullcontext()
    if args.master == "surrogate":
        surrogate_master.install("gp", "cut", 3.0)
    else:
        master = variants._master_replaced("random_box", args.seed)

    # The boxes, with the best feasible objective at the end of each.
    from gemseo_bilevel_outer_approximation.algos.opt.core import (
        outer_approximation_optimizer as core,
    )

    solves, seconds = [], [0.0]
    inner = core.OuterApproximationOptimizer._execute_doe

    def execute_doe(self, i_k):
        for a in np.atleast_2d(i_k):
            solves.append({
                "box": np.asarray(a, float).reshape(-1, 10).argmax(1).tolist(),
                "designs_before": len(trace.seen),
            })
        return inner(self, i_k)

    core.OuterApproximationOptimizer._execute_doe = execute_doe
    with master:
        solve = core.OuterApproximationOptimizer._solve_milp

        def timed(self, *a, **k):
            t = time.time()
            try:
                return solve(self, *a, **k)
            finally:
                seconds[0] += time.time() - t

        core.OuterApproximationOptimizer._solve_milp = timed
        study.CONFIGURATIONS["box_low"]["settings"] = {}
        extra = study.run_box(spec, "box_low")
    before, n_before = (trace.best[-1] if trace.best else None), len(trace.seen)
    print("before the final MMA", before, n_before, "designs", flush=True)
    trace.budget = args.budget
    with suppress(study.BudgetReachedError):
        polish(spec, trace.x_best.copy(), args.budget - n_before)

    args.out.mkdir(parents=True, exist_ok=True)
    record = trace.record(
        name,
        preset=study.PRESET,
        budget=args.budget,
        reserve=args.reserve,
        seed=args.seed,
        design_seed=args.design_seed,
        before_polish=before,
        designs_before_polish=n_before,
        master_s=seconds[0],
        boxes=solves,
        **extra,
    )
    (args.out / f"{name}.json").write_text(json.dumps(record) + "\n")
    print(
        name,
        "C =",
        record["compliance"],
        record["designs"],
        "designs,",
        len(solves),
        "boxes proposed,",
        round(seconds[0]),
        "s of master,",
        round(record["time_s"]),
        "s",
        flush=True,
    )


if __name__ == "__main__":
    main()

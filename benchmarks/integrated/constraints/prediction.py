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
"""Step 3 of ``NOTES.md``: how well the constraints of the next boxes are predicted.

Usage: ``prediction.py <file> <problem> <seed>``, or ``prediction.py <file>`` for the
table.
"""

from __future__ import annotations

import json
import sys
import warnings
from collections import defaultdict
from contextlib import suppress
from logging import CRITICAL
from logging import disable
from pathlib import Path

import numpy as np
from benchmarks.integrated.constraints.methods import Counter
from benchmarks.integrated.constraints.methods import Stop
from benchmarks.integrated.constraints.methods import create_scenario
from benchmarks.integrated.constraints.points import ConstraintSplines
from benchmarks.integrated.constraints.points import least_violation
from benchmarks.integrated.constraints.problems import NAMES
from gemseo.algos.design_space import DesignSpace
from gemseo.algos.opt.factory import OptimizationLibraryFactory
from gemseo.algos.optimization_problem import OptimizationProblem
from gemseo.core.mdo_functions.mdo_function import MDOFunction
from gemseo_box_subdivision._fitted_coefficients import fit
from gemseo_box_subdivision._fitted_master import MODELS
from scipy.stats import rankdata
from scipy.stats import spearmanr

SIZES = (50, 100, 200)
TOLERANCE = 1e-4
"""The tolerance on the constraints of the sub-problems of the package."""


def solve_box(counter: Counter, box: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the solution of a box after six iterations, and its constraints."""
    space = DesignSpace()
    low = box / 10
    space.add_variable(
        "x", len(box), lower_bound=low, upper_bound=low + 0.1, value=low + 0.05
    )
    problem = OptimizationProblem(space)
    problem.objective = MDOFunction(counter.f, "f", jac=counter.df)
    problem.add_constraint(
        MDOFunction(counter.g, "g", jac=counter.dg), constraint_type="ineq"
    )
    result = OptimizationLibraryFactory().execute(
        problem, algo_name="SLSQP", max_iter=6
    )
    x = result.x_opt.real
    return x, counter.g(x)


def score(predicted: np.ndarray, computed: np.ndarray, threshold: float) -> dict:
    """Return the rank correlation and the shares of boxes correctly predicted."""
    feasible, said = computed <= TOLERANCE, predicted <= threshold
    both = feasible.any() and not feasible.all()
    varies = np.ptp(predicted) > 0 and np.ptp(computed) > 0
    # A constant prediction ranks nothing: its correlation counts as zero.
    rank = float(spearmanr(predicted, computed)[0]) if varies else 0.0
    order = (
        rankdata(-predicted)[feasible].sum() - feasible.sum() * (feasible.sum() + 1) / 2
    )
    return {
        "rank": None if np.ptp(computed) == 0 else rank,
        "area": float(order / (feasible.sum() * (~feasible).sum())) if both else None,
        "correct": float((feasible == said).mean()),
        "balanced": float(said[feasible].mean() + (~said[~feasible]).mean()) / 2
        if both
        else None,
        "feasible": float(feasible.mean()),
        "said": float(said.mean()),
    }


def study(name: str, seed: int) -> list[dict]:
    """Return the scores of the models on a problem."""
    train = Counter(name, 10**6)
    scenario = create_scenario(train, seed, "oa_sub")
    memory = scenario.formulation.sub_problem_scenario_adapter.memory
    add, rng, rows = memory.add, np.random.default_rng(seed), []

    def record(box) -> None:  # noqa: ANN001
        add(box)
        size = len(memory.boxes)
        if size in SIZES and size not in {row["size"] for row in rows}:
            rows.extend(compare(name, seed, train, memory, rng))
        if size >= SIZES[-1]:
            raise Stop

    memory.add = record
    with suppress(Stop):
        scenario.execute()
    return rows


def compare(name, seed, train, memory, rng) -> list[dict]:  # noqa: ANN001
    """Return the scores of the models for the boxes solved so far."""
    n, test = train.n, Counter(name, 10**6)
    boxes = list(memory.boxes.values())
    best = min(boxes, key=lambda box: box.rank)
    tests = {}
    while len(tests) < 100:
        box = best.intervals.copy()
        moved = rng.choice(n, rng.integers(1, 4), replace=False)
        box[moved] = rng.integers(0, 10, len(moved))
        if box.tobytes() not in memory.boxes:
            tests[box.tobytes()] = box
    results = [solve_box(test, box) for box in tests.values()]
    x = np.array([r[0] for r in results])
    g = np.array([r[1] for r in results])
    violation = (g * (g > TOLERANCE)).sum(axis=1)
    worst = g.max(axis=1)
    base = {"problem": name, "seed": seed, "size": len(boxes), "calls": train.cost}

    # The model of the package, as in ``FittedMaster.__fit_violations``.
    designs = np.array([memory.encode(box.intervals) for box in boxes])
    values = np.array([box.violation for box in boxes])
    one_hots = np.array([memory.encode(box) for box in tests.values()])
    rows = []
    # The function caps the values from their median: where more than half of the boxes
    # are feasible, all the violations become zero. The cap does not act on opposites.
    for label, sign in (("violation", 1), ("violation, uncapped", -1)):
        slope = sign * fit(designs, sign * values, memory.sizes, 0.0)
        rest = values - designs @ slope
        cut, mean = rest.max() + one_hots @ slope, rest.mean() + one_hots @ slope
        rows += [
            {**base, "model": label, **score(cut, violation, 1e-6)},
            {**base, "model": f"{label}, mean", **score(mean, violation, 1e-6)},
        ]

    splines = ConstraintSplines(train)
    splines.update()
    for model in [m for m in MODELS if m != "boxes"]:
        splines.fit(best.position, *model)
        _, coefficients, constants = splines.fits[best.position.tobytes(), model[0]]
        table = np.moveaxis(splines.evaluate(coefficients, 10), -1, 0)
        error = splines.error(model, best.position)
        points = splines.predict_constraints(model, best.position, x, False)
        ranks = [spearmanr(points[:, i], g[:, i])[0] for i in range(train.m)]
        for anchor in (False, True):
            least = np.array([
                least_violation(table, constants + error * anchor, box)
                for box in tests.values()
            ])
            label = f"splines {model[0]}" + ", anchored" * anchor
            # The violation computed is zero or the largest one: both are ranked.
            row = score(least, np.where(worst > TOLERANCE, violation, 0), 1e-9)
            rows.append({
                **base,
                "model": label,
                **row,
                "each": float(np.nanmean(ranks)),
            })
    return rows


def report(path: Path) -> None:
    """Print the means of the scores."""
    rows = [json.loads(line) for line in path.open()]
    groups = defaultdict(list)
    for row in rows:
        kind = row["problem"].split("_")[1]
        kind = kind if kind in "abc" else row["problem"]
        for key in (kind, row["problem"] + " "):
            groups[key, row["size"], row["model"]].append(row)
            groups[key, 0, row["model"]].append(row)
    names = ("rank", "area", "balanced", "correct", "each", "feasible", "said")
    print("problems  boxes model" + " " * 24 + "".join(f"{n:>9s}" for n in names))
    for (kind, size, model), group in sorted(groups.items()):
        means = []
        for name in names:
            values = [r[name] for r in group if r.get(name) is not None]
            means.append(np.mean(values) if values else np.nan)
        label = size or "all"
        print(
            f"{kind:12s}{label!s:>4s} {model:26s}", "".join(f"{v:9.2f}" for v in means)
        )


if __name__ == "__main__":
    disable(CRITICAL)
    warnings.filterwarnings("ignore")
    file = Path(sys.argv[1])
    if len(sys.argv) == 2:
        report(file)
    else:
        assert sys.argv[2] in NAMES
        results = study(sys.argv[2], int(sys.argv[3]))
        with file.open("a") as stream:
            stream.writelines(json.dumps(row) + "\n" for row in results)

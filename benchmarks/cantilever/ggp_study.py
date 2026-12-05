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
r"""Compare the methods on the short cantilever of the GGP package, at one budget.

The problem is the preset ``short_cantilever`` of the GGP package, built by its
``benchmarks/sc2d_box_subdivision.py``: 18 bars of the generalized geometry
projection, 108 design variables, the objective :math:`\log(C + 1)` under the
volume constraint, MMA with the settings of ``mmasub.m``, the finite element
problem solved by FEniCS with a direct solver. The protocol is that of the
first runs of the method on this problem: every local solve is capped at
:data:`MAX_ITER` iterations of MMA, the master proposes :data:`PROBES` boxes
per iteration, the multistart makes at most :data:`BOXES` local solves, and
every run stops at :data:`BUDGET` distinct designs analysed, the number of
designs of the first run of the box subdivision:

``mma``
    MMA from the design of the preset, until it converges;
``multistart``
    MMA from the design of the preset, then from :data:`BOXES` minus one designs
    whose bar poses are drawn uniformly within the bounds, the sizes being those
    of the preset;
``box_low``
    the box subdivision in the configuration of the analytic benchmarks: the
    pose of every bar, its centre and its angle, divided into ten intervals,
    the Hamming trust region of radius two, the convexity swept;
``box_high``
    the box subdivision in the configuration for high dimensions: the poses
    divided into two intervals, the Euclidean trust region starting at the
    diameter of the subdivision, the master solved by HiGHS with a limit of
    :data:`NODE_LIMIT` nodes.
``cmaes``, ``ipop_cmaes``
    CMA-ES from the design of the preset, with a step size of a quarter of the
    range, without restart and with restarts doubling the population, on the
    objective plus :data:`PENALTY` times the violation of the volume constraint.

The classic tunneling method is run by ``classic_tunneling.py`` with the budget
of the box subdivision. Run in the GGP environment, from the GGP repository:

    python <this repository>/benchmarks/cantilever/ggp_study.py box_low \
        --out benchmarks/ggp_study
    python <this repository>/benchmarks/cantilever/ggp_study.py summary \
        --out benchmarks/ggp_study

Each run writes ``<out>/<method>.json``: the best feasible objective, the
design, and the best feasible objective after each new design.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from contextlib import suppress
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path("benchmarks").resolve()))
import sc2d_box_subdivision as sc2d  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ggp_presets import select_preset  # noqa: E402

PRESET = "short_cantilever"
"""The preset of the GGP package."""

BUDGET = 56000
"""The distinct designs analysed by a run, beyond which it stops."""

MAX_ITER = 1800
"""The iterations of MMA of a local solve: a box, a start, a search."""

PROBES = 9
"""The boxes proposed by the master at each iteration."""

BOXES = 63
"""The local solves of the multistart, the boxes of the first run of the box
subdivision."""

NODE_LIMIT = 1000
"""The nodes of the branch and bound of HiGHS in the configuration for high
dimensions."""

TOLERANCE = 1e-6
"""The volume constraint value up to which a design is feasible."""

SEED = 1
"""The seed of the random starts of the multistart."""

CONFIGURATIONS = {
    "box_low": {"n_subdivisions": 10, "settings": {}},
    "box_high": {
        "n_subdivisions": 2,
        "settings": {
            "trust_region_metric": "euclidean",
            "trust_region_schedule": "diameter",
            "master_milp_solver": "highs",
            "master_node_limit": NODE_LIMIT,
        },
    },
}
"""The settings of the two configurations of the box subdivision."""


class BudgetReachedError(Exception):
    """Raised before the analysis of a design beyond the budget."""


class Trace:
    """The distinct designs analysed, stopping the run at the budget."""

    def __init__(self, budget: int, cache: Path | None = None) -> None:  # noqa: D107
        self.budget = budget
        self.seen: set[bytes] = set()
        self.best: list[float] = []
        self.x_best: np.ndarray | None = None
        self.start = time.time()
        self.cache_path = cache
        self.cache: dict[bytes, np.ndarray] = {}
        self.cache_file = None
        if cache is not None:
            self._load_cache()

    def _load_cache(self) -> None:
        """Read the analyses of an interrupted run, to replay them without solving.

        A record is the design, the objective, the volume constraint and the
        gradient of the objective with respect to the element densities; a record
        cut by the interruption is dropped. The records are indexed by
        :meth:`_open_cache`, at the first analysis, once their width is known.
        """
        path = self.cache_path
        self._pending = np.fromfile(path, dtype=np.float64) if path.exists() else None

    def _open_cache(self, size: int) -> None:
        """Index the records of the cache and open it for appending."""
        n_x = self.n_x
        width = n_x + 2 + size
        data = self._pending
        if data is not None:
            n = data.size // width
            records = data[: n * width].reshape(n, width)
            for row in records:
                self.cache[row[:n_x].tobytes()] = row[n_x:].copy()
            with self.cache_path.open("r+b") as stream:
                stream.truncate(n * width * 8)
        self._pending = None
        self.cache_file = self.cache_path.open("ab")

    def install(self) -> None:
        """Wrap the physics of every history built by ``sc2d``."""
        original = sc2d._History.__init__  # noqa: SLF001
        trace = self

        def __init__(history, geometry, physics):  # noqa: ANN001, N807
            solve = physics._run  # noqa: SLF001

            def _run(input_data=None):  # noqa: ANN001, ANN202
                x = np.asarray(geometry.local_data["x_vars"]).ravel()
                key = x.round(12).tobytes()
                new = key not in trace.seen
                if new and len(trace.seen) >= trace.budget:
                    raise BudgetReachedError
                if trace.cache_path is not None and trace.cache_file is None:
                    trace.n_x = x.size
                    trace._open_cache(physics.num_elements)  # noqa: SLF001
                stored = trace.cache.get(x.tobytes())
                if stored is not None:
                    if input_data is not None:
                        physics.local_data.update(input_data)
                    physics.local_data["compliance"] = stored[:1].copy()
                    physics.local_data["volume"] = stored[1:2].copy()
                    physics.dj_drhoE = stored[2:].copy()
                    n = physics.num_elements
                    physics.dv_drhoV = np.ones(n) * (100.0 / (physics.volfrac * n))
                    out = None
                else:
                    out = solve(input_data)
                    if trace.cache_file is not None:
                        row = np.concatenate((
                            x,
                            np.ravel(physics.local_data["compliance"])[:1],
                            np.ravel(physics.local_data["volume"])[:1],
                            np.ravel(physics.dj_drhoE),
                        ))
                        trace.cache_file.write(row.astype(np.float64).tobytes())
                        trace.cache_file.flush()
                        trace.cache[x.tobytes()] = row[x.size :].copy()
                if new:
                    trace.seen.add(key)
                    value = float(np.ravel(physics.local_data["compliance"])[0])
                    volume = float(np.ravel(physics.local_data["volume"])[0])
                    previous = trace.best[-1] if trace.best else np.inf
                    if volume <= TOLERANCE and value < previous:
                        trace.x_best = x.copy()
                        previous = value
                    trace.best.append(previous)
                return out

            physics._run = _run  # noqa: SLF001
            original(history, geometry, physics)

        sc2d._History.__init__ = __init__  # noqa: SLF001

    def record(self, method: str, **extra: object) -> dict:
        """Return the record of the run."""
        best = np.asarray(self.best)
        finite = np.isfinite(best)
        value = float(best[-1]) if finite.any() else float("nan")
        to_best = int(np.argmax(best == value)) + 1 if finite.any() else -1
        return {
            "method": method,
            "objective": value,
            "compliance": float(np.expm1(value)),
            "designs": len(self.seen),
            "designs_to_best": to_best,
            "time_s": time.time() - self.start,
            "x_best": None if self.x_best is None else self.x_best.tolist(),
            "best": [float(v) for v in best],
            **extra,
        }


def run_mma(spec) -> dict:  # noqa: ANN001
    """Run MMA from the design of the preset until it converges."""
    with suppress(BudgetReachedError):
        sc2d.run_baseline(spec)
    return {"max_iter": spec.solver.max_iter}


def run_multistart(spec, trace: Trace) -> dict:  # noqa: ANN001
    """Run MMA from the preset's design, then from random poses, to the budget."""
    from gemseo import create_design_space  # noqa: PLC0415
    from gemseo import create_scenario  # noqa: PLC0415

    geometry, physics, x_init, _ = sc2d.build_disciplines(spec)
    sc2d._History(geometry, physics)  # noqa: SLF001
    rng = np.random.default_rng(SEED)
    options = dict(spec.solver.options)
    options["algo_name"] = spec.solver.algorithm
    options["max_iter"] = MAX_ITER
    starts = 0
    while starts < BOXES and len(trace.seen) < trace.budget:
        x0 = x_init.copy()
        if starts:
            for slot in (0, 1, 4):
                x0[slot :: sc2d.VPC] = rng.uniform(0.0, 1.0, x0[slot :: sc2d.VPC].size)
        design_space = create_design_space()
        design_space.add_variable(
            "x_vars", size=x0.size, lower_bound=0.0, upper_bound=1.0, value=x0
        )
        scenario = create_scenario(
            [geometry, physics],
            objective_name="compliance",
            design_space=design_space,
            formulation_name="MDF",
        )
        scenario.add_constraint(
            "volume", constraint_type="ineq", positive=False, value=0.0
        )
        starts += 1
        try:
            scenario.execute(**options)
        except BudgetReachedError:
            break
    return {"starts": starts, "max_iter": MAX_ITER}


def run_box(spec, method: str) -> dict:  # noqa: ANN001
    """Run a configuration of the box subdivision to the budget."""
    import gemseo_box_subdivision.settings as settings_module  # noqa: PLC0415

    configuration = CONFIGURATIONS[method]
    swept = settings_module.SweptBoxSubdivisionSettings

    def configured(**settings: object) -> object:
        return swept(**{**settings, **configuration["settings"]})

    settings_module.SweptBoxSubdivisionSettings = configured
    args = SimpleNamespace(
        subdivide="layout",
        n_components=spec.formulation.num_components,
        n_subdivisions=configuration["n_subdivisions"],
        formulation="normalized",
        trust_region_radius=2,
        n_parallel_points=PROBES,
        master_max_iter=10**6,
        sub_max_iter=MAX_ITER,
        sub_algo="MMA",
        convexity=None,
    )
    with suppress(BudgetReachedError):
        sc2d.run_box_subdivision(spec, args)
    return {
        "n_subdivisions": configuration["n_subdivisions"],
        "probes": PROBES,
        "max_iter": MAX_ITER,
        **{k: v for k, v in configuration["settings"].items()},
    }


PENALTY = 1000.0
"""The weight of the volume violation for the methods that take no constraint."""

SIGMA = 0.25
"""The initial step size of CMA-ES, a quarter of the range, as on the analytic
problems."""


def penalized_objective(spec, trace: Trace):  # noqa: ANN001, ANN201
    """Return the objective plus the weighted violation, and the initial design."""
    geometry, physics, x_init, _ = sc2d.build_disciplines(spec)
    sc2d._History(geometry, physics)  # noqa: SLF001

    def objective(x: np.ndarray) -> float:
        x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
        rho = geometry.execute({"x_vars": x})
        out = physics.execute({"rho_E": rho["rho_E"], "rho_V": rho["rho_V"]})
        volume = float(np.ravel(out["volume"])[0])
        return float(np.ravel(out["compliance"])[0]) + PENALTY * max(0.0, volume)

    return objective, x_init


def run_cmaes(spec, trace: Trace, restarts: bool) -> dict:  # noqa: ANN001
    """Run CMA-ES from the initial design, with restarts doubling the population."""
    import cma  # noqa: PLC0415

    objective, x_init = penalized_objective(spec, trace)
    generations: list[int] = []
    popsize = 4 + int(3 * np.log(x_init.size))
    run = 0
    with suppress(BudgetReachedError):
        while True:
            strategy = cma.CMAEvolutionStrategy(
                x_init,
                SIGMA,
                {"bounds": [0.0, 1.0], "popsize": popsize, "seed": SEED + run,
                 "verbose": -9},
            )
            while not strategy.stop():
                population = strategy.ask()
                generations.append(len(population))
                strategy.tell(population, [objective(x) for x in population])
            if not restarts:
                break
            run += 1
            popsize *= 2
    return {"generations": generations, "sigma0": SIGMA, "penalty": PENALTY}


GE_EGO_DESIGNS = 1000
"""The designs analysed by GE-EGO, its surrogate costing more as they grow."""


def run_ge_ego(spec, trace: Trace) -> dict:  # noqa: ANN001
    """Run EGO on the gradient-enhanced surrogate GEKPLS of SMT, as on the
    analytic problems, on the objective plus the weighted violation."""
    from gemseo.core.chains.chain import MDOChain  # noqa: PLC0415
    from smt.applications import EGO  # noqa: PLC0415
    from smt.design_space import DesignSpace  # noqa: PLC0415
    from smt.surrogate_models import GEKPLS  # noqa: PLC0415

    geometry, physics, x_init, _ = sc2d.build_disciplines(spec)
    sc2d._History(geometry, physics)  # noqa: SLF001
    chain = MDOChain([geometry, physics])
    chain.add_differentiated_inputs(["x_vars"])
    chain.add_differentiated_outputs(["compliance", "volume"])

    def objective(x: np.ndarray) -> np.ndarray:
        rows = []
        for row in np.atleast_2d(x):
            jacobian = chain.linearize({"x_vars": np.clip(row, 0.0, 1.0)})
            value = float(np.ravel(chain.local_data["compliance"])[0])
            volume = float(np.ravel(chain.local_data["volume"])[0])
            gradient = np.ravel(jacobian["compliance"]["x_vars"])
            if volume > 0:
                value += PENALTY * volume
                gradient = gradient + PENALTY * np.ravel(jacobian["volume"]["x_vars"])
            rows.append([value, *gradient])
        return np.array(rows)

    n_doe = min(5 * x_init.size, trace.budget // 2)
    components = 3
    surrogate = GEKPLS(
        design_space=DesignSpace(np.array([[0.0, 1.0]] * x_init.size)),
        n_comp=components,
        extra_points=components,
        print_global=False,
    )
    with suppress(BudgetReachedError):
        EGO(
            n_iter=max(1, trace.budget - n_doe),
            criterion="EI",
            n_doe=n_doe,
            surrogate=surrogate,
            seed=SEED,
        ).optimize(fun=objective)
    return {"n_doe": n_doe, "n_comp": components, "penalty": PENALTY}


def summary(out: Path) -> None:
    """Print the runs of a directory, the tunneling included."""
    rows = []
    for path in sorted(out.glob("*.json")):
        record = json.loads(path.read_text())
        if "objective" in record:
            rows.append((record["method"], record))
    for method, record in sorted(rows, key=lambda row: row[1]["objective"]):
        print(  # noqa: T201
            f"{method:>12}: C = {record['compliance']:.3f}, "
            f"log(C+1) = {record['objective']:.5f}, "
            f"{record['designs_to_best']} to the best of {record['designs']} designs, "
            f"{record['time_s']:.0f} s"
        )


def main() -> None:
    """Run one method, or summarize the runs."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "method", choices=(
            "mma", "multistart", "box_low", "box_high", "cmaes", "ipop_cmaes", "ge_ego", "summary",
        ),
    )
    parser.add_argument("--preset", default=PRESET)
    parser.add_argument("--budget", type=int, default=BUDGET)
    parser.add_argument("--max-iter", type=int, default=MAX_ITER)
    parser.add_argument("--probes", type=int, default=PROBES)
    parser.add_argument("--boxes", type=int, default=BOXES)
    parser.add_argument("--out", type=Path, default=Path("benchmarks/ggp_study"))
    parser.add_argument(
        "--cache",
        type=Path,
        help="the file of the analyses, replayed without solving to resume a run",
    )
    args = parser.parse_args()
    globals().update(MAX_ITER=args.max_iter, PROBES=args.probes, BOXES=args.boxes)
    if args.method == "summary":
        summary(args.out)
        return

    select_preset(sc2d, args.preset)
    trace = Trace(args.budget, args.cache)
    trace.install()
    if args.method == "mma":
        spec = sc2d.load_spec(max_iter=args.budget)
        extra = run_mma(spec)
    else:
        spec = sc2d.load_spec()
        if args.method == "ge_ego":
            extra = run_ge_ego(spec, trace)
        elif args.method in ("cmaes", "ipop_cmaes"):
            extra = run_cmaes(spec, trace, restarts=args.method == "ipop_cmaes")
        elif args.method == "multistart":
            extra = run_multistart(spec, trace)
        else:
            extra = run_box(spec, args.method)

    args.out.mkdir(parents=True, exist_ok=True)
    record = trace.record(args.method, preset=args.preset, budget=args.budget, **extra)
    (args.out / f"{args.method}.json").write_text(json.dumps(record) + "\n")
    print(  # noqa: T201
        f"{args.method}: C = {record['compliance']:.3f}, "
        f"{record['designs']} designs, {record['time_s']:.0f} s"
    )


if __name__ == "__main__":
    main()

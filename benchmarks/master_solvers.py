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
"""Solvers of the literature in place of the master of the bi-level formulation.

The loop of the master is replaced as a whole: a solver of integer black-box
problems receives a function of the indices of the intervals, whose value is that
of the sub-problem solved by the package in the box. Everything else is common to
the solvers: ten intervals, the 20 covering boxes evaluated first and given to the
solver, the sub-problems (10 iterations of SLSQP), the budget of 2500 equivalent
evaluations, and the final local optimization (10 evaluations per variable).

A box already solved costs nothing. A solver that stops, or that proposes 200
boxes already solved in a row, is started again with another seed; after 5 such
starts without a new box, the next box is drawn at random (field ``fills``).

Solvers: ``nomad``, ``rbfopt``, ``casmopolitan``, ``smac``, ``cmawm`` (CMA-ES with
margin), ``uniform`` (a random unsolved box), ``gpseq`` (the surrogate master, one
box at a time), ``smtint``, ``smtgower``, ``smtehh`` (SMT with ordered integers, the
Gower distance, or the exponential hypersphere kernel reduced by partial least
squares; with a final ``0``, the search of SMT for the next box). In the loop of the package: ``gp`` (the surrogate master),
``randomtr`` (a random box of the trust region), ``oa`` (the outer approximation); ``gpfull`` and
``oafull`` ignore the tolerances of GEMSEO and the stall that end it early. ``oalsqfull``
and ``oaselfull`` are ``oafull`` with the slopes corrected along the differences of the
boxes, instead of the Hamming correction: by the least squares of the master, or by the
equalities on a selection of the boxes (``adaptive_correction = "selection"``).

Usage:
    python -m benchmarks.master_solvers <solver> <problem> <dimension> <seed>
    python -m benchmarks.master_solvers all <out.jsonl> <solvers> <dimension> <problems> <seeds>
"""

# ruff: noqa
import json
import os
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np

from benchmarks import surrogate_master as sm

core = sm.core
SUB_ITER = int(os.environ.get("SUB_ITER", "10"))
RESERVE, COVERS, BUDGET = 10, 2, 2500
INFO = {}


class Repeated(Exception):
    """The solver no longer proposes new boxes."""


class Boxes:
    """The value of the boxes, over the indices of the intervals."""

    def __init__(self, evaluate, n, m, seed):
        self.evaluate, self.n, self.m = evaluate, n, m
        self.rng = np.random.default_rng(seed)
        self.values, self.order = {}, []
        self.repeats, self.calls, self.time = 0, 0, 0.0
        self.error = None

    def __call__(self, z):
        if self.error is not None:
            raise self.error
        z = np.clip(np.rint(np.asarray(z, float)), 0, self.m - 1).astype(np.int64)
        key = z.tobytes()
        self.calls += 1
        if key in self.values:
            self.repeats += 1
            if self.repeats >= 200:
                self.error = Repeated()
                raise self.error
            return self.values[key]
        self.repeats = 0
        t = time.time()
        try:
            value = self.evaluate(z)
        except BaseException as error:
            # Kept: a solver may catch the exceptions of its black box.
            self.error = error
            raise
        finally:
            self.time += time.time() - t
        self.values[key] = value
        self.order.append(z)
        return value

    @property
    def Z(self):
        return np.array(self.order)

    @property
    def f(self):
        return np.array([self.values[z.tobytes()] for z in self.order])

    @property
    def best(self):
        return self.order[int(np.argmin(self.f))]

    def unsolved(self):
        while True:
            z = self.rng.integers(0, self.m, self.n)
            if z.tobytes() not in self.values:
                return z

    def start(self, attempt):
        """Return the best box, then random unsolved ones for the restarts."""
        return self.best if attempt == 0 else self.unsolved()


def uniform(boxes, seed, attempt):
    while True:
        boxes(boxes.unsolved())


def gpseq(boxes, seed, attempt):
    s = sm.Surrogate("gp", boxes.n, boxes.m)
    k = 0
    while True:
        Z, f = boxes.Z, boxes.f
        s.fit(Z, f, k % 4 == 0)
        first = list(Z[np.argsort(f, kind="stable")[:3]])
        z, _, _ = sm.cuts_master(s, float(k % 4), set(boxes.values), first)
        boxes(boxes.unsolved() if z is None else z)
        k += 1


def nomad(boxes, seed, attempt):
    import PyNomad

    def black_box(x):
        try:
            value = boxes([x.get_coord(i) for i in range(boxes.n)])
        except Exception:
            # The run is over, and ends with the exception kept. NOMAD crashes on a long
            # series of failed evaluations, so it receives the worst value until it stops.
            value = max(boxes.values.values(), default=0.0)
        x.setBBO(repr(float(value)).encode("utf-8"))
        return 1

    n = boxes.n
    params = [
        f"DIMENSION {n}",
        "BB_INPUT_TYPE ( " + "I " * n + ")",
        "BB_OUTPUT_TYPE OBJ",
        "MAX_BB_EVAL 1000",
        "MAX_EVAL 3000",
        f"SEED {seed % 100000 + attempt}",
        "DISPLAY_DEGREE 0",
        "DISPLAY_ALL_EVAL no",
    ]
    PyNomad.optimize(
        black_box,
        [float(v) for v in boxes.start(attempt)],
        [0.0] * n,
        [boxes.m - 1.0] * n,
        params,
    )
    if boxes.error is not None:
        raise boxes.error


def rbfopt(boxes, seed, attempt):
    import rbfopt as r

    path = Path(sys.executable).parent
    settings = r.RbfoptSettings(
        max_iterations=100000,
        max_evaluations=100000,
        max_cycles=100000,
        max_clock_time=1e9,
        rand_seed=seed + attempt,
        minlp_solver_path=str(path / "bonmin"),
        nlp_solver_path=str(path / "ipopt"),
    )
    n = boxes.n
    # Its model needs n + 1 points: the next boxes of the covering design.
    for z in sm.covering_boxes(boxes.order[0], boxes.m, 2 + n // boxes.m):
        if len(boxes.order) > n:
            break
        boxes(z)
    black_box = r.RbfoptUserBlackBox(
        n, np.zeros(n), np.full(n, boxes.m - 1.0), np.array(["I"] * n), boxes
    )
    algorithm = r.RbfoptAlgorithm(
        settings,
        black_box,
        init_node_pos=boxes.Z.astype(float),
        init_node_val=boxes.f,
        do_init_strategy=False,
    )
    algorithm.set_output_stream(open(os.devnull, "w"))
    algorithm.optimize()


def casmopolitan(boxes, seed, attempt):
    sys.path.insert(0, os.environ["CASMOPOLITAN"])
    import random

    import torch
    from bo.optimizer import Optimizer

    torch.set_num_threads(1)
    for f in (np.random.seed, random.seed, torch.manual_seed):
        f(seed + attempt)
    # The settings of its script on categorical problems.
    solver = Optimizer(
        np.full(boxes.n, boxes.m),
        n_init=20,
        use_ard=False,
        kernel_type="transformed_overlap",
        acq="ei",
        noise_variance=1e-6,
    )
    solver.batch_size = solver.casmopolitan.batch_size = 1
    solver.restart()
    solver.X_init = np.zeros((0, boxes.n))
    for z, value in zip(boxes.Z.astype(float), boxes.f):
        solver.casmopolitan._X = np.vstack((solver.casmopolitan._X, z))
        solver.casmopolitan._fX = np.vstack((solver.casmopolitan._fX, [[value]]))
    while True:
        z = solver.suggest(1)
        solver.observe(z, [boxes(z[0])])


def smac(boxes, seed, attempt):
    import logging
    import tempfile

    from ConfigSpace import Configuration
    from ConfigSpace import ConfigurationSpace
    from ConfigSpace import Integer
    from smac import HyperparameterOptimizationFacade as Facade
    from smac import Scenario
    from smac.runhistory.dataclasses import TrialInfo
    from smac.runhistory.dataclasses import TrialValue

    names = [f"z{i:02d}" for i in range(boxes.n)]
    space = ConfigurationSpace(seed=seed + attempt)
    space.add([Integer(name, (0, boxes.m - 1)) for name in names])
    with tempfile.TemporaryDirectory() as directory:
        scenario = Scenario(
            space,
            deterministic=True,
            n_trials=100000,
            seed=seed + attempt,
            output_directory=Path(directory),
        )
        solver = Facade(
            scenario,
            lambda config, seed=0: 0.0,
            initial_design=Facade.get_initial_design(
                scenario, n_configs=0, additional_configs=[]
            ),
            logging_level=logging.ERROR,
            overwrite=True,
        )
        for z, value in zip(boxes.Z, boxes.f):
            config = Configuration(space, dict(zip(names, map(int, z))))
            solver.tell(TrialInfo(config=config, seed=0), TrialValue(cost=float(value)))
        while True:
            info = solver.ask()
            value = boxes([info.config[name] for name in names])
            solver.tell(info, TrialValue(cost=float(value)))


def cmawm(boxes, seed, attempt):
    from cmaes import CMAwM

    n, m = boxes.n, boxes.m
    solver = CMAwM(
        mean=boxes.start(attempt).astype(float),
        sigma=m / 4,
        bounds=np.tile([0.0, m - 1.0], (n, 1)),
        steps=np.ones(n),
        seed=seed + attempt,
    )
    while not solver.should_stop():
        batch = []
        for _ in range(solver.population_size):
            x, tell = solver.ask()
            batch.append((tell, boxes(x)))
        solver.tell(batch)


def smt(boxes, seed, attempt, kernel, own):
    """The efficient global optimization of SMT, with its kernels of mixed variables.

    ``own`` keeps the search of SMT for the expected improvement: SLSQP from 20
    random points. As SMT rounds the variables, the improvement is a step function
    there, and the best of the 20 points is returned. Otherwise the improvement of
    the same model is maximized by a local search over the unsolved boxes.
    """
    os.environ["USE_NUMBA_JIT"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    sys.path.append(os.environ["SMT"])
    from smt.applications import EGO
    from smt.design_space import CategoricalVariable
    from smt.design_space import DesignSpace
    from smt.design_space import IntegerVariable
    from smt.surrogate_models import KPLS
    from smt.surrogate_models import KRG
    from smt.surrogate_models import MixIntKernelType

    n, m = boxes.n, boxes.m
    rng = np.random.default_rng([seed, attempt])
    while True:
        Z, f = boxes.Z, boxes.f
        number = int(rng.integers(2**31))
        common = dict(print_global=False, seed=number)
        if kernel == "int":
            space = DesignSpace(
                [IntegerVariable(0, m - 1) for _ in range(n)], seed=number
            )
            model = KRG(design_space=space, **common)
        else:
            space = DesignSpace(
                [CategoricalVariable([str(i) for i in range(m)]) for _ in range(n)],
                seed=number,
            )
            if kernel == "gower":
                model = KRG(
                    design_space=space,
                    categorical_kernel=MixIntKernelType.GOWER,
                    **common,
                )
            else:
                model = KPLS(
                    design_space=space,
                    categorical_kernel=MixIntKernelType.EXP_HOMO_HSPHERE,
                    cat_kernel_comps=[2] * n,
                    n_comp=2,
                    **common,
                )
        ego = EGO(
            surrogate=model,
            xdoe=Z.astype(float),
            ydoe=f[:, None],
            n_iter=1,
            seed=number,
        )
        X, Y = ego._setup_optimizer(None)
        if own:
            z, success = ego._find_best_point(X, Y)
            boxes(z[0] if success else boxes.unsolved())
            continue
        ego._train_gpr(X, Y)

        def improvement(C):
            """Sort by the expected improvement, then by the mean where it vanishes."""
            C = np.array([
                c
                for c in np.unique(C, axis=0)
                if c.astype(np.int64).tobytes() not in boxes.values
            ])
            if not len(C):
                return C, np.empty((0, 2))
            C = C.astype(float)
            v = np.column_stack((
                np.ravel(ego.EI(C)),
                -np.ravel(ego.gpr.predict_values(C)),
            ))
            order = np.lexsort((-v[:, 1], -v[:, 0]))
            return C[order], v[order]

        first = Z[np.argsort(f, kind="stable")[:3]]
        C, v = improvement(
            np.vstack(
                [rng.integers(0, m, (200, n))] + [sm.neighbours(z, m, 1) for z in first]
            )
        )
        found = []
        for z, value in zip(C[:3], v[:3]):
            for _ in range(20):
                D, w = improvement(sm.neighbours(z.astype(np.int64), m, 1))
                if not len(D) or tuple(w[0]) <= tuple(value):
                    break
                z, value = D[0], w[0]
            found.append((tuple(value), tuple(z)))
        boxes(np.array(max(found)[1]))


def _smt(kernel, own):
    return lambda boxes, seed, attempt: smt(boxes, seed, attempt, kernel, own)


SOLVERS = {
    f.__name__: f for f in (uniform, gpseq, nomad, rbfopt, casmopolitan, smac, cmawm)
}
for kernel in ("int", "gower", "ehh"):
    SOLVERS["smt" + kernel] = _smt(kernel, False)
    SOLVERS["smt" + kernel + "0"] = _smt(kernel, True)
PACKAGE = (
    "gp",
    "gpfull",
    "randomtr",
    "randomtrfull",
    "oa",
    "oafull",
    "oalsqfull",
    "oaselfull",
)


def correct_along_differences(selection):
    """Correct the slopes along the differences of the boxes, as before Hamming."""
    from gemseo_box_subdivision import _secant_fix as fix

    correction, corrected = fix.correction, fix.corrected_slopes
    INFO["corrections"] = 0

    def new_corrected(
        alpha, slopes, values, margin, master_slopes=None, mode="selection"
    ):
        assert mode == "selection" and master_slopes is not None
        INFO["corrections"] += 1
        return (
            corrected(alpha, slopes, values, margin, master_slopes)
            if selection
            else master_slopes
        )

    fix.correction = lambda mode: correction("selection")
    fix.corrected_slopes = new_corrected


def ignore_tolerances():
    """Keep the tolerances of GEMSEO from ending the loop over the boxes.

    The driver of the master stops when the values of the last three boxes, or
    their one-hot vectors, are close, and the master after 20 iterations without
    progress, whatever the budget left. The tolerances of
    the sub-problems are unchanged.
    """
    from gemseo.algos.stop_criteria import BaseToleranceTester

    check, optimize = (
        BaseToleranceTester.check,
        core.OuterApproximationOptimizer.optimize,
    )
    outer = []

    def new_check(self, problem, raise_exception=False, **kwargs):
        if any(problem is p for p in outer):
            return False
        return check(self, problem, raise_exception, **kwargs)

    def new_optimize(self, **settings):
        outer.append(self.problem)
        settings["upper_bound_stall"] = 10**9
        return optimize(self, **settings)

    BaseToleranceTester.check = new_check
    core.OuterApproximationOptimizer.optimize = new_optimize


def install(solver, seed):
    """Replace the loop of the master by a solver."""

    def optimize(self, **settings):
        self.n_catalogues = self.design_space.n_catalogues
        self.n_members = {
            k: int(self.design_space.variable_sizes[k] / v)
            for k, v in self.n_catalogues.items()
        }
        self.gradient_free = settings.get("gradient_free", False)
        self.n_processes = 1
        sizes = [
            self.n_catalogues[v]
            for v in self.design_space.variable_names
            for _ in range(self.n_members[v])
        ]
        n, m = len(sizes), sizes[0]
        assert set(sizes) == {sm.INTERVALS}
        objective = self.problem.objective.name

        def evaluate(z):
            alpha = np.eye(m)[z].ravel()
            self._execute_doe(alpha[None])
            return float(
                np.real(
                    np.ravel(
                        self.problem.database.get_function_value(objective, alpha)
                    )[0]
                )
            )

        from benchmarks.baselines import BudgetExceededError

        boxes = Boxes(evaluate, n, m, seed)
        start = (
            np
            .asarray(self.design_space.get_current_value(), float)
            .reshape(n, m)
            .argmax(1)
        )
        begin = time.time()
        restarts = fills = stuck = 0
        try:
            for z in sm.covering_boxes(start, m, COVERS):
                boxes(z)
            while True:
                solved = len(boxes.values)
                try:
                    SOLVERS[solver](boxes, seed, restarts)
                except Repeated:
                    pass
                boxes.error, boxes.repeats = None, 0
                restarts += 1
                stuck = stuck + 1 if len(boxes.values) == solved else 0
                if stuck >= 5:
                    fills, stuck = fills + 1, 0
                    boxes(boxes.unsolved())
        except (BudgetExceededError, KeyError) as error:
            # A budget spent in a gradient ends as a KeyError of the adapter.
            INFO["end"] = type(error).__name__
        except Exception:
            traceback.print_exc()
            sys.stderr.flush()
            os._exit(1)
        f = boxes.f
        INFO.update(
            boxes=len(f),
            calls=boxes.calls,
            restarts=restarts,
            fills=fills,
            best_box=int(np.argmin(f)),
            best_cover=float(f[:20].min()),
            first=float(f[0]),
            master_s=round(time.time() - begin - boxes.time, 1),
        )
        raise BudgetExceededError

    core.OuterApproximationOptimizer.optimize = optimize


def main(solver, prob, dim, seed):
    from benchmarks import variants
    from benchmarks.problems import PROBLEMS

    warnings.filterwarnings("ignore")
    t = time.time()
    run = lambda: sm.run_polished(
        solver, PROBLEMS[prob], dim, seed, BUDGET, SUB_ITER, RESERVE
    )
    if solver in PACKAGE:
        sm.install_design(COVERS)
        if solver in ("gp", "gpfull"):
            sm.install("gp", "cut", 3.0)
        if solver in ("oalsqfull", "oaselfull"):
            correct_along_differences(solver == "oaselfull")
        if solver.endswith("full"):
            ignore_tolerances()
        if solver in ("randomtr", "randomtrfull"):
            with variants._master_replaced("random_box", seed):
                best, cost, before, _ = run()
        else:
            best, cost, before, _ = run()
    else:
        install(solver, seed)
        ignore_tolerances()
        best, cost, before, _ = run()
    print(
        "\nRESULT "
        + json.dumps({
            "mode": solver,
            "problem": prob,
            "dim": dim,
            "seed": seed,
            "best": float(best),
            "cost": int(cost),
            "t": round(time.time() - t, 1),
            "before_polish": float(before),
            **({} if sm.INTERVALS == 10 else {"intervals": sm.INTERVALS}),
            **({} if SUB_ITER == 10 else {"sub_iter": SUB_ITER}),
            **INFO,
        }),
        flush=True,
    )
    os._exit(0)


def run_all(out, solvers, dim, problems, seeds):
    import subprocess
    from concurrent.futures import ThreadPoolExecutor

    path = Path(out)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()
    done = {
        (r["mode"], r["problem"], r["seed"])
        for r in map(json.loads, path.read_text().splitlines())
    }
    tasks = [
        (o, p, s)
        for s in map(int, seeds.split(","))
        for p in problems.split(",")
        for o in solvers.split(",")
        if (o, p, s) not in done
    ]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    }

    def launch(t):
        q = subprocess.run(
            [
                sys.executable,
                "-m",
                "benchmarks.master_solvers",
                t[0],
                t[1],
                dim,
                str(t[2]),
            ],
            env=env,
            capture_output=True,
            text=True,
        )
        lines = [x[7:] for x in q.stdout.splitlines() if x.startswith("RESULT ")]
        if not lines:
            print("FAILED", t, q.stderr[-1500:], flush=True)
            return
        with path.open("a") as f:
            f.write(lines[0] + "\n")

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        list(pool.map(launch, tasks))
    print("ALL DONE", len(path.read_text().splitlines()), "runs in", out)


if __name__ == "__main__":
    if sys.argv[1] == "all":
        run_all(*sys.argv[2:])
    else:
        main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))

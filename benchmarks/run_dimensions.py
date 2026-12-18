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
"""Run the method, its ablations and the baselines in 10 and 20 variables.

The budget is that of five variables, $2500$ equivalent evaluations, whatever
the dimension, so that the evaluations per variable decrease as the dimension
increases. The methods are run on the four problems from the twenty starting
points of :mod:`benchmarks.run_statistics`:

- the swept configuration with the default density, two subdivisions per
  variable (``swept``), with eight and sixteen probes (``probes_8``,
  ``probes_16``), and with ten subdivisions per variable (``density_10``), also
  with eight and sixteen probes (``density_10_probes_8``,
  ``density_10_probes_16``);
- its ablations at the default density, a random box within the trust region
  (``random_box``) and slopes set to zero (``zero_slopes``);
- the multistart algorithm, CMA-ES and IPOP-CMA-ES, DIRECT with and without its
  local bias, MLSL and the classic tunneling method.

Each run is made in a process of its own, since CBC, which solves the master
problems, aborts on some of the larger ones; such a run counts as a failure.
EGO, limited to $500$ evaluations by the cost of its surrogate model, is not run.
The targets of the data profiles of each dimension are generated from the runs
of all these methods. The method is compared with each other one by the tests of
:mod:`benchmarks.statistics`, the Holm correction running over the four problems
and the other methods. Five variables are summarized from the runs of
:mod:`benchmarks.run_statistics` and :mod:`benchmarks.run_review`, which have the
same budget, against the published targets; there, the ablations were run with
ten subdivisions per variable. The summary is written to
``docs/_static/dimensions.json``.

```shell
OMP_NUM_THREADS=1 python -m benchmarks.run_dimensions
```
"""

from __future__ import annotations

import json
import logging
import warnings
from statistics import median

from benchmarks import data_profiles
from benchmarks.problems import PROBLEMS
from benchmarks.run_statistics import CACHE
from benchmarks.run_statistics import SEEDS
from benchmarks.statistics import change_points
from benchmarks.statistics import compare
from benchmarks.statistics import compare_areas
from benchmarks.statistics import run_area

DIMENSIONS = (10, 20)
"""The numbers of design variables run here."""

BUDGET = 2500
"""The budget of every method and dimension, that of five variables."""

METHODS = (
    "swept",
    "density_10",
    "probes_8",
    "probes_16",
    "density_10_probes_8",
    "density_10_probes_16",
    "random_box",
    "zero_slopes",
    "multistart",
    "cmaes",
    "ipop_cmaes",
    "direct",
    "direct_global",
    "mlsl",
    "tunneling",
)
"""The methods, the reference first."""

REFERENCE = "swept"
"""The method the others are compared with in 10 and 20 variables."""


OUTPUT = data_profiles.OUTPUT.with_name("dimensions.json")
"""The file of the summaries."""

ABORTS = CACHE / "dimensions-aborts.json"
"""The runs whose process was aborted by the solver of the master problem."""

SCIP_RUNS = CACHE / "dimensions-scip.jsonl"
"""The runs aborted by CBC and made again with SCIP as master solver."""

RUN_MEMORY: int | None = None
"""The address space a run may take, in bytes, or ``None`` for no limit; a run
exceeding it fails and is counted as a failure."""

RUN_TIMEOUT: float | None = None
"""The wall time after which a run is stopped and counted as a failure, in
seconds, or ``None`` for no limit."""


def _table(runs: list[dict], targets: dict, dimension: int) -> dict:
    """Return the outcome of every run, keyed by method, problem and seed."""
    table = {}
    for run in runs:
        run = {**run, "history": data_profiles.expand_history(run["history"])}  # noqa: PLW2901
        problem = run["problem"]
        optimum = PROBLEMS[problem].optimum(dimension)
        gap = run["best"] - optimum
        table[run["method"], problem, run["seed"]] = {
            "gap": gap,
            "cost": run["cost_adjoint"],
            "reached": gap <= data_profiles.TOLERANCE * max(1.0, abs(optimum)),
            "area": run_area(run["history"], targets[problem], BUDGET),
            "history": change_points(run["history"]),
        }
    return table


def _summary(
    table: dict, methods: tuple[str, ...], problems: tuple[str, ...] | None = None
) -> dict:
    """Return the success, the median distance and cost, and the mean area.

    Args:
        table: The outcome of each run, by method, problem and seed.
        methods: The methods.
        problems: The problems; if ``None``, :data:`data_profiles.PROBLEM_NAMES`.

    Returns:
        The summary of each method that ran on every problem and seed.
    """
    problems = data_profiles.PROBLEM_NAMES if problems is None else problems
    return {
        method: {
            "area": sum(table[method, p, s]["area"] for p in problems for s in SEEDS)
            / (len(problems) * len(SEEDS)),
            **{
                problem: {
                    "reached": sum(table[method, problem, s]["reached"] for s in SEEDS),
                    "median_gap": median(
                        table[method, problem, s]["gap"] for s in SEEDS
                    ),
                    "median_cost": median(
                        table[method, problem, s]["cost"] for s in SEEDS
                    ),
                }
                for problem in problems
            },
        }
        for method in methods
        if all((method, p, s) in table for p in problems for s in SEEDS)
    }


EASY = ("griewank",)
"""The problems that become easier for local searches as the dimension grows.

The Griewank function (Locatelli, 2003); the summaries are also given
without them.
"""


def without_easy(
    table: dict, reference: str, methods: tuple[str, ...]
) -> dict[str, object]:
    """Return the summary and the differences of areas without :data:`EASY`.

    The targets are those of all the problems.

    Args:
        table: The outcome of each run, by method, problem and seed.
        reference: The method compared with the others.
        methods: The methods.

    Returns:
        The problems, the summary and the differences of the areas.
    """
    problems = tuple(p for p in data_profiles.PROBLEM_NAMES if p not in EASY)
    summary = _summary(table, methods, problems)
    others = tuple(m for m in summary if m != reference)
    return {
        "problems": list(problems),
        "summary": summary,
        "areas": compare_areas(table, reference, others, problems)
        if reference in summary
        else [],
    }


def _five_variables() -> dict:
    """Return the summary of five variables, from the runs already made."""
    published = json.loads(data_profiles.OUTPUT.read_text(encoding="utf-8"))
    targets = published["dimensions"]["5"]["targets"]
    runs = [
        json.loads(line)
        for name in ("5.jsonl", "review-5.jsonl")
        for line in (CACHE / name).read_text().splitlines()
    ]
    runs = [run for run in runs if run["method"] in METHODS]
    summary = _summary(_table(runs, targets, 5), METHODS)
    return {"budget": BUDGET, "summary": summary}


def _collect(dimension: int, cache=None) -> list:  # noqa: ANN001
    """Run the missing runs of a dimension, each in a process of its own.

    CBC may abort in C++ on the larger master problems, which kills the process
    making the run; each run is therefore made in a process of its own, four at
    a time. A run whose process aborts is made again with SCIP as master solver,
    by :mod:`benchmarks.rerun_with_scip`, and recorded in :data:`SCIP_RUNS`; if it
    aborts again, it is recorded in :data:`ABORTS` and counted as a failure.

    Args:
        dimension: The number of design variables.
        cache: The file of the runs;
            if ``None``, ``dimensions-{dimension}.jsonl``.

    Returns:
        The outcome of every run that finished.
    """
    import sys  # noqa: PLC0415
    from concurrent.futures import ThreadPoolExecutor  # noqa: PLC0415

    if cache is None:
        cache = CACHE / f"dimensions-{dimension}.jsonl"
    done = (
        {
            (r["method"], r["problem"], r["seed"])
            for r in map(json.loads, cache.read_text().splitlines())
        }
        if cache.exists()
        else set()
    )
    aborts = json.loads(ABORTS.read_text()) if ABORTS.exists() else []
    known = {tuple(a) for a in aborts}
    tasks = [
        (method, problem, seed)
        for method in METHODS
        for problem in data_profiles.PROBLEM_NAMES
        for seed in SEEDS
        if (method, problem, seed) not in done
        and (dimension, method, problem, seed) not in known
    ]

    def run(task: tuple[str, str, int]) -> tuple | None:
        method, problem, seed = task
        code = (
            "from benchmarks import data_profiles;"
            "from pathlib import Path;"
            f"data_profiles.collect({dimension}, ({method!r},),"
            f" problem_names=({problem!r},), seeds=({seed},),"
            f" max_workers=1, cache=Path({str(cache)!r}), budget={BUDGET})"
        )
        returncode = _run_capped([sys.executable, "-c", code])
        if returncode == 0:
            return None
        print(f"{task}: return code {returncode}", file=sys.stderr, flush=True)  # noqa: T201
        if returncode is None:
            # Stopped at the time cap: SCIP would not be faster.
            return (dimension, *task)
        # The abort of CBC is deterministic: the run is made again with SCIP.
        returncode = _run_capped([
            sys.executable,
            "-m",
            "benchmarks.rerun_with_scip",
            str(dimension),
            method,
            problem,
            str(seed),
            str(BUDGET),
            str(cache),
        ])
        if returncode == 0:
            with SCIP_RUNS.open("a") as file:
                file.write(json.dumps([dimension, *task]) + "\n")
            return None
        return (dimension, *task)

    with ThreadPoolExecutor(4) as executor:
        aborts += [list(a) for a in executor.map(run, tasks) if a is not None]
    ABORTS.write_text(json.dumps(aborts) + "\n")
    return _finished(cache)


def retry_aborts(dimension: int, cache, timeout: float, memory: int | None) -> list:  # noqa: ANN001
    """Make again the aborted runs of :data:`METHODS`, with other caps.

    The aborts of the methods on :data:`data_profiles.PROBLEM_NAMES` are removed
    from :data:`ABORTS`, and the runs are made again, each with the wall time
    ``timeout`` and the address space ``memory``; a run aborting again is recorded
    in :data:`ABORTS` again.

    Args:
        dimension: The number of design variables.
        cache: The file of the runs.
        timeout: The wall time after which a run is stopped.
        memory: The address space a run may take; if ``None``, no limit.

    Returns:
        The outcome of every run that finished.
    """
    global RUN_TIMEOUT, RUN_MEMORY  # noqa: PLW0603
    aborts = json.loads(ABORTS.read_text()) if ABORTS.exists() else []
    kept = [
        abort
        for abort in aborts
        if not (
            abort[0] == dimension
            and abort[1] in METHODS
            and abort[2] in data_profiles.PROBLEM_NAMES
        )
    ]
    ABORTS.write_text(json.dumps(kept) + "\n")
    RUN_TIMEOUT, RUN_MEMORY = timeout, memory
    return _collect(dimension, cache)


def _run_capped(command: list[str]) -> int | None:
    """Run a command in a process group of its own, stopped at the time cap.

    Args:
        command: The command.

    Returns:
        The return code, or ``None`` when the command was stopped at
        :data:`RUN_TIMEOUT`.
    """
    import os  # noqa: PLC0415
    import resource  # noqa: PLC0415
    import signal  # noqa: PLC0415
    import subprocess  # noqa: PLC0415

    def limit_memory() -> None:
        if RUN_MEMORY:
            resource.setrlimit(resource.RLIMIT_AS, (RUN_MEMORY, RUN_MEMORY))

    process = subprocess.Popen(  # noqa: S603
        command,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
        preexec_fn=limit_memory,  # noqa: PLW1509
    )
    try:
        return process.wait(timeout=RUN_TIMEOUT)
    except subprocess.TimeoutExpired:
        # The run makes its own worker process, which the group includes.
        os.killpg(process.pid, signal.SIGKILL)
        process.wait()
        return None


def _finished(cache) -> list:  # noqa: ANN001
    """Return the finished runs of a cache as results."""
    from benchmarks.baselines import Result  # noqa: PLC0415

    runs = [json.loads(line) for line in cache.read_text().splitlines()]
    return [
        Result(**{**run, "history": data_profiles.expand_history(run["history"])})
        for run in runs
    ]


def _add_aborts(table: dict, dimension: int) -> None:
    """Count the runs aborted by the solver of the master problem as failures."""
    aborts = json.loads(ABORTS.read_text()) if ABORTS.exists() else []
    for d, method, problem, seed in aborts:
        if d == dimension and (method, problem, seed) not in table:
            table[method, problem, seed] = {
                "gap": float("inf"),
                "cost": BUDGET,
                "reached": False,
                "area": 0.0,
                "history": [],
            }


def _print(output: dict, dimension: int) -> None:
    """Print the area, the success and the median distance of every method."""
    for name, entry in output["summary"].items():
        print(  # noqa: T201
            f"{dimension:>3} {name:>14} area {entry['area']:.2f} "
            + " ".join(
                f"{p[:4]} {entry[p]['reached']:>2} {entry[p]['median_gap']:.3g}"
                for p in data_profiles.PROBLEM_NAMES
            ),
            flush=True,
        )


def main() -> None:
    """Run every method in 10 and 20 variables and write the summaries."""
    logging.disable(logging.CRITICAL)
    warnings.simplefilter("ignore")
    output = {}
    for dimension in DIMENSIONS:
        results = _collect(dimension)
        print(f"{dimension} variables: {len(results)} runs", flush=True)  # noqa: T201
        targets = data_profiles.compute_targets(results)
        runs = [
            json.loads(line)
            for line in (CACHE / f"dimensions-{dimension}.jsonl")
            .read_text()
            .splitlines()
        ]
        table = _table(runs, targets, dimension)
        _add_aborts(table, dimension)
        problems = data_profiles.PROBLEM_NAMES
        others = tuple(m for m in METHODS if m != REFERENCE)
        tests = compare(table, REFERENCE, others, problems)
        areas = compare_areas(table, REFERENCE, others, problems)
        output[str(dimension)] = {
            "budget": BUDGET,
            "summary": _summary(table, METHODS),
            "tests": tests,
            "areas": areas,
            "without_easy": without_easy(table, REFERENCE, METHODS),
        }
        _print(output[str(dimension)], dimension)
    if all((CACHE / name).exists() for name in ("5.jsonl", "review-5.jsonl")):
        output = {"5": _five_variables(), **output}
    else:
        # The runs in five variables are those of the steps baselines and
        # review, which may run on another machine: the summary is then written
        # without them, and complete once their runs are in the cache.
        print("five variables: runs of the steps baselines and review missing")  # noqa: T201
    OUTPUT.write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

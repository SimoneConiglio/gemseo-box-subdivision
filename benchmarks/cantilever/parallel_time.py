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
r"""The time of the cantilever runs as a function of the local solves run at once.

The runs of ``ggp_study.py`` and ``classic_tunneling.py`` analyse their designs one
after the other. Their local solves are however not all dependent on each other:

- the sub-problems proposed by one iteration of the master problem of the box
  subdivision are independent, and the next iteration waits for all of them;
- the starts of the multistart approach are independent;
- the designs of one generation of CMA-ES, IPOP-CMA-ES or the differential
  evolution are independent, and the next generation waits for all of them;
- the minimizations and tunneling phases of the classic tunneling method form
  one sequence.

With :math:`P` local solves run at once and every analysis taking the same time,
the time of a run, counted in analyses, follows from the length of its local
solves: the local solves of an iteration, or all the starts, are assigned in
their order to the first worker available. The time to a target is the earliest
time at which a feasible design of compliance at most the target is analysed.
The time of the master problem is not counted.

    python benchmarks/cantilever/parallel_time.py extract \
        --logs <directory of the logs of the runs>
    python benchmarks/cantilever/parallel_time.py plot

``extract`` reads the analyses written by ``ggp_study.py --cache`` and writes
``tasks.json``, the local solves of each run and the improvements of the
compliance within each of them; ``plot`` draws the figure from it.
"""

from __future__ import annotations

import argparse
import heapq
import json
import re
from pathlib import Path

import numpy as np

OUT = Path("benchmarks/shards/ggp-cantilever-mna")
"""The directory of the runs on the short cantilever problem."""

N_VARIABLES = 108
"""The design variables."""

N_ELEMENTS = 1800
"""The finite elements, whose densities the gradient of a record holds."""

POSES = (0, 1, 4)
"""The slots of the pose of a bar: the centre and the angle."""

VPC = 6
"""The variables per bar."""

SEED = 1
"""The seed of the random starts of the multistart approach."""

POPULATION = 15
"""The population of the differential evolution, per design variable."""

TOLERANCE = 1e-6
"""The volume constraint value up to which a design is feasible."""


def read_cache(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return the designs and their compliance, infinite when infeasible."""
    width = N_VARIABLES + 2 + N_ELEMENTS
    data = np.memmap(path, dtype=np.float64, mode="r").reshape(-1, width)
    x = np.array(data[:, :N_VARIABLES])
    compliance = np.expm1(np.array(data[:, N_VARIABLES]))
    compliance[np.array(data[:, N_VARIABLES + 1]) > TOLERANCE] = np.inf
    return x, compliance


def improvements(compliance: np.ndarray) -> list[list[float]]:
    """Return the offsets, from one, at which the best compliance improves."""
    best = np.minimum.accumulate(compliance)
    with np.errstate(invalid="ignore"):
        steps = np.flatnonzero(np.diff(np.concatenate(([np.inf], best))) < 0)
    return [[int(i) + 1, float(best[i])] for i in steps]


def tasks_of(compliance: np.ndarray, starts: np.ndarray) -> list[dict]:
    """Split the analyses of a run into its local solves."""
    bounds = np.append(starts, compliance.size)
    return [
        {"length": int(b - a), "improvements": improvements(compliance[a:b])}
        for a, b in zip(bounds[:-1], bounds[1:])
    ]


def box_rounds(log: Path) -> list[int]:
    """Return the number of sub-problems of each iteration of the master."""
    pattern = re.compile(r"Start sub_problem execution|: iteration \d+$")
    sizes, count = [], 0
    for line in log.read_text().splitlines():
        match = pattern.search(line)
        if match is None:
            continue
        if match.group().startswith("Start"):
            count += 1
        else:
            sizes.append(count)
            count = 0
    return [*sizes, count] if count else sizes


def box_starts(x: np.ndarray, n_subdivisions: int) -> np.ndarray:
    """Return the analyses at the centre of a box, where a sub-problem starts."""
    poses = x[:, [b * VPC + s for b in range(x.shape[1] // VPC) for s in POSES]]
    fraction = (poses * n_subdivisions) % 1.0
    return np.flatnonzero(np.all(np.abs(fraction - 0.5) < 1e-9, axis=1))


def multistart_starts(x: np.ndarray, n_starts: int) -> np.ndarray:
    """Return the analyses of the starting designs of the multistart approach."""
    rng = np.random.default_rng(SEED)
    keys = {row.tobytes(): i for i, row in reversed(list(enumerate(x)))}
    starts = [0]
    for _ in range(1, n_starts):
        x0 = x[0].copy()
        for slot in POSES:
            x0[slot::VPC] = rng.uniform(0.0, 1.0, x0[slot::VPC].size)
        if x0.tobytes() not in keys:
            break
        starts.append(keys[x0.tobytes()])
    return np.asarray(starts)


def extract(logs: Path) -> None:
    """Write the local solves of every run to ``tasks.json``."""
    runs = {}
    for method, n_subdivisions in (("box_low", 10), ("box_high", 2)):
        x, compliance = read_cache(OUT / f"{method}.cache.bin")
        starts = box_starts(x, n_subdivisions)
        tasks = tasks_of(compliance, starts)
        sizes = box_rounds(logs / f"{method}.log")
        if sum(sizes) != len(tasks):
            msg = f"{method}: {sum(sizes)} sub-problems logged, {len(tasks)} found"
            raise ValueError(msg)
        bounds = np.cumsum([0, *sizes])
        runs[method] = [tasks[a:b] for a, b in zip(bounds[:-1], bounds[1:])]
    x, compliance = read_cache(OUT / "multistart.cache.bin")
    record = json.loads((OUT / "multistart.json").read_text())
    runs["multistart"] = [tasks_of(compliance, multistart_starts(x, record["starts"]))]
    for method in ("cmaes", "ipop_cmaes", "differential_evolution"):
        path = OUT / f"{method}.cache.bin"
        if not path.exists():
            continue
        _, compliance = read_cache(path)
        record = json.loads((OUT / f"{method}.json").read_text())
        sizes = np.asarray(record["generations"])
        if method == "differential_evolution":
            # The callback of SciPy follows the first generation only, so that
            # the first size also holds the initial population.
            population = POPULATION * N_VARIABLES
            sizes = np.concatenate([
                [population] * (size // population) + [size % population] * int(size % population > 0)
                for size in sizes
            ])
        ends = np.minimum(np.cumsum(sizes), compliance.size)
        begins = np.concatenate(([0], ends[:-1]))
        runs[method] = [
            [{"length": int(b - a), "unit": True,
              "improvements": improvements(compliance[a:b])}]
            for a, b in zip(begins, ends) if b > a
        ]
    tunneling = json.loads((OUT / "tunneling" / "tunneling_summary.json").read_text())
    runs["tunneling"] = [[{
        "length": tunneling["designs"],
        "improvements": [[int(n), float(c)] for n, c in tunneling["best_history"]],
    }]]
    mma = json.loads((OUT / "mma.json").read_text())
    runs["mma"] = [[{
        "length": mma["designs"],
        "improvements": improvements(np.expm1(np.asarray(mma["best"]))),
    }]]
    (OUT / "tasks.json").write_text(json.dumps(runs) + "\n")
    for method, rounds in runs.items():
        print(  # noqa: T201
            f"{method}: {len(rounds)} rounds, {sum(len(r) for r in rounds)} local "
            f"solves, {sum(t['length'] for r in rounds for t in r)} analyses"
        )


def time_to_target(rounds: list[list[dict]], workers: int, target: float) -> float:
    """Return the time, in analyses, to a feasible design at most the target."""
    clock = 0.0
    for tasks in rounds:
        if tasks[0].get("unit"):
            size = tasks[0]["length"]
            reached = [o for o, c in tasks[0]["improvements"] if c <= target]
            if reached:
                return clock + np.ceil(reached[0] / workers)
            clock += np.ceil(size / workers)
            continue
        free = [0.0] * min(workers, len(tasks))
        heapq.heapify(free)
        best, end = np.inf, 0.0
        for task in tasks:
            begin = heapq.heappop(free)
            heapq.heappush(free, begin + task["length"])
            end = max(end, begin + task["length"])
            reached = [o for o, c in task["improvements"] if c <= target]
            if reached:
                best = min(best, clock + begin + reached[0])
        if np.isfinite(best):
            return best
        clock += end
    return np.inf


def history(rounds: list[list[dict]], workers: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the times, in analyses, and the best feasible compliance then."""
    events, clock = [], 0.0
    for tasks in rounds:
        if tasks[0].get("unit"):
            events += [(clock + np.ceil(o / workers), c) for o, c in tasks[0]["improvements"]]
            clock += np.ceil(tasks[0]["length"] / workers)
            continue
        free = [0.0] * min(workers, len(tasks))
        heapq.heapify(free)
        end = 0.0
        for task in tasks:
            begin = heapq.heappop(free)
            heapq.heappush(free, begin + task["length"])
            end = max(end, begin + task["length"])
            events += [(clock + begin + o, c) for o, c in task["improvements"]]
        clock += end
    events.sort()
    time = np.array([t for t, _ in events] + [clock])
    best = np.minimum.accumulate([c for _, c in events] + [np.inf])
    best[-1] = best[-2] if len(best) > 1 else np.inf
    return time, best


def plot_history(runs: dict, styles: dict, path: Path) -> None:
    """Draw the best feasible compliance against the time, for one and 64 workers."""
    import matplotlib.pyplot as plt  # noqa: PLC0415

    figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
    for ax, workers in zip(axes, (1, 64)):
        for method, (label, colour, line) in styles.items():
            if method not in runs:
                continue
            time, best = history(runs[method], workers)
            ax.step(time, best, where="post", color=colour, ls=line, lw=1.3, label=label)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(10, 60000)
        ax.set_ylim(70, 1e5)
        ax.set_title(f"$P = {workers}$ local solves run at once", fontsize=8)
        ax.set_xlabel("time, in analyses", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3, which="both")
    axes[0].set_ylabel("best feasible $C$", fontsize=8)
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, fontsize=7, loc="lower center", ncol=3,
                  bbox_to_anchor=(0.5, -0.2))
    figure.savefig(path, dpi=200, bbox_inches="tight")


def plot(targets: tuple[float, ...], path: Path) -> None:
    """Draw the time to each target against the local solves run at once."""
    import matplotlib as mpl  # noqa: PLC0415

    mpl.use("Agg")
    import matplotlib.pyplot as plt  # noqa: PLC0415

    runs = json.loads((OUT / "tasks.json").read_text())
    styles = {
        "box_low": ("box subdivision, ten intervals (9 probes)", "C3", "-"),
        "multistart": ("multistart (58 starts)", "C1", "-"),
        "tunneling": ("classic tunneling", "C4", "-"),
        "mma": ("MMA", "C0", ":"),
        "box_high": ("box subdivision, two intervals (9 probes)", "C2", "--"),
        "cmaes": ("CMA-ES", "C5", "-"),
        "ipop_cmaes": ("IPOP-CMA-ES", "C6", "--"),
        "differential_evolution": ("differential evolution", "C7", "-"),
    }
    workers = np.unique(np.round(np.logspace(0, 11, 300, base=2)).astype(int))
    figure, axes = plt.subplots(1, len(targets), figsize=(7.2, 3.2), sharey=True)
    for ax, target in zip(np.atleast_1d(axes), targets):
        for method, (label, colour, line) in styles.items():
            if method not in runs:
                continue
            time = np.array([time_to_target(runs[method], p, target) for p in workers])
            if np.isfinite(time).any():
                ax.step(workers, time, where="post", color=colour, ls=line, lw=1.3,
                        label=label)
            print(  # noqa: T201
                f"C <= {target}: {method}: P=1 {time[0]:.0f}, "
                f"P=9 {time[workers == 9][0]:.0f}, P=64 {time[workers == 64][0]:.0f}, "
                f"P=2048 {time[-1]:.0f}"
            )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ticks = [1, 9, 64, 512, 2048]
        ax.set_xticks(ticks, [str(t) for t in ticks])
        ax.set_title(f"best feasible $C \\leq {target:g}$", fontsize=8)
        ax.set_xlabel("local solves run at once $P$", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3, which="both")
    np.atleast_1d(axes)[0].set_ylabel("time, in analyses", fontsize=8)
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    figure.legend(handles, labels, fontsize=7, loc="lower center", ncol=2,
                  bbox_to_anchor=(0.5, -0.2))
    figure.savefig(path, dpi=200, bbox_inches="tight")
    plot_history(runs, styles, path.with_name(path.stem + "_history.png"))


def main() -> None:
    """Extract the local solves of the runs, or draw the figure."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("action", choices=("extract", "plot"))
    parser.add_argument("--logs", type=Path)
    parser.add_argument("--targets", type=float, nargs="+", default=(84.035, 83.122, 82.464))
    parser.add_argument("--figure", type=Path, default=Path("paper/figures/cantilever_parallel.png"))
    args = parser.parse_args()
    if args.action == "extract":
        extract(args.logs)
    else:
        plot(tuple(args.targets), args.figure)


if __name__ == "__main__":
    main()

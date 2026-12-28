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
"""Run the baselines of the paper on the problems with shifted bounds.

The starting points, the budget and the settings are those of the paper. The runs
are kept in ``benchmarks/shards/shifted``; the runs already there are skipped.

Usage: python -m benchmarks.run_shifted <method>,... <dimension>,... [<seed>,...]
"""

# ruff: noqa
import sys
from pathlib import Path

from benchmarks import data_profiles

PROBLEMS = (
    "rastrigin_shifted",
    "ackley_shifted",
    "griewank_shifted",
    "styblinski_tang_shifted",
)
SEEDS = (11, *range(101, 1920, 101))
OUT = Path(__file__).parent / "shards" / "shifted"

if __name__ == "__main__":
    methods, dimensions = sys.argv[1].split(","), sys.argv[2].split(",")
    seeds = tuple(map(int, sys.argv[3].split(","))) if len(sys.argv) > 3 else SEEDS
    assert len(SEEDS) == 20, SEEDS
    for method in methods:
        for dimension in map(int, dimensions):
            for problem in PROBLEMS:
                path = OUT / f"{dimension}-{method}-{problem}.jsonl"
                budget = 200 if method == "gekpls" else 2500
                runs = data_profiles.collect(
                    dimension,
                    (method,),
                    (problem,),
                    seeds,
                    None,
                    path,
                    budget,
                    OUT / f"{dimension}-{method}-{problem}-failures.json",
                )
                print(dimension, method, problem, len(runs), "runs", flush=True)

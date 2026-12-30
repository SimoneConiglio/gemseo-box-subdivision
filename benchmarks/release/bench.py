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
"""Run the variants given as arguments, skipping the finished runs."""

# ruff: noqa
import sys, json, os, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

D = Path(__file__).parent
OUT = D / os.environ.get("RUNS", "confirmation.jsonl")
A = [
    (p, n)
    for n in (10, 20)
    for p in "ackley ackley_shifted griewank levy lunacek michalewicz rastrigin rastrigin_rotated rastrigin_shifted schwefel styblinski_tang styblinski_tang_rotated".split()
]
B = [
    ("beam_clamped_1.5", 10),
    ("beam_clamped_6", 10),
    ("beam_simple_3", 10),
    ("beam_simple_6", 10),
    ("beam_clamped_6", 20),
    ("beam_simple_1.5", 20),
    ("beam_simple_3", 20),
    ("beam_simple_6", 20),
]
P = A + B
SEEDS = range(*map(int, os.environ.get("SEEDS", "9001,9021").split(",")))
if __name__ == "__main__":
    done = (
        {
            (r["variant"], r["problem"], r["dim"], r["seed"])
            for r in map(json.loads, OUT.open())
        }
        if OUT.exists()
        else set()
    )
    T = [
        (v, p, n, s)
        for v in sys.argv[1:]
        for s in SEEDS
        for p, n in P
        if (v, p, n, s) not in done
    ]

    def go(t):
        q = subprocess.run(
            [
                sys.executable,
                "-W",
                "ignore",
                "-m",
                "benchmarks.release.algorithm",
                *map(str, t),
            ],
            capture_output=True,
            text=True,
        )
        l = [x[2:] for x in q.stdout.splitlines() if x.startswith("R ")]
        if l:
            with OUT.open("a") as f:
                f.write(l[0] + "\n")
        else:
            print("FAILED", t, q.stderr[-400:], flush=True)

    with ThreadPoolExecutor(4) as e:
        list(e.map(go, T))
    print("DONE", len(T))

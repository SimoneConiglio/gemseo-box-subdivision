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
"""Long multistarts for the optima which are not known: ``reference4.py <file>``.

Section 4 of ``PROTOCOL4.md``: 100 000 calls, after all the runs of the test.
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures import as_completed
from pathlib import Path

import numpy as np
from benchmarks.integrated import families4
from benchmarks.integrated import reference3

reference3.families = families4

if __name__ == "__main__":
    out = Path(sys.argv[1])
    rows = [json.loads(line) for line in out.open()] if out.exists() else []
    done = {(r["p"], r["n"], r["s"]) for r in rows}
    runs = [r for r in families4.RUNS if np.isnan(families4.build(*r).optimum)]
    with ProcessPoolExecutor(4) as pool:
        tasks = [pool.submit(reference3.search, r) for r in runs if r not in done]
        for task in as_completed(tasks):
            with out.open("a") as file:
                file.write(json.dumps(task.result()) + "\n")
    print("DONE", len(tasks), flush=True)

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

"""Check that a machine reproduces a stored run of the method exactly.

The first run of ``benchmarks/shards/problems/2-swept-rastrigin.jsonl`` is made
again; its best value and its numbers of evaluations must be those stored.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

from benchmarks import data_profiles

stored = json.loads(
    Path("benchmarks/shards/problems/2-swept-rastrigin.jsonl")
    .read_text()
    .splitlines()[0]
)
with tempfile.TemporaryDirectory() as directory:
    cache = Path(directory) / "check.jsonl"
    data_profiles.collect(
        2,
        (stored["method"],),
        problem_names=(stored["problem"],),
        seeds=(stored["seed"],),
        max_workers=1,
        cache=cache,
        budget=stored["budget"],
    )
    run = json.loads(cache.read_text().splitlines()[0])
keys = ("best", "n_objective", "n_gradient")
same = all(run[key] == stored[key] for key in keys)
sys.exit(0 if same else 1)

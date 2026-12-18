"""Check that a machine reproduces a stored run of the method exactly.

The first run of ``benchmarks/shards/problems/2-swept-rastrigin.jsonl`` is made
again; its best value and its numbers of evaluations must be those stored.
"""

import json
import sys
import tempfile
from pathlib import Path

from benchmarks import data_profiles

stored = json.loads(
    Path("benchmarks/shards/problems/2-swept-rastrigin.jsonl").read_text().splitlines()[0]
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
print({key: (stored[key], run[key]) for key in keys}, "OK" if same else "DIFFERENT")
sys.exit(0 if same else 1)

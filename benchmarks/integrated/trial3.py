"""The decision of section 3 of ``PROTOCOL3.md``: ``trial3.py <runs of oriented>``."""
# ruff: noqa
import gzip, json, sys
from pathlib import Path
import numpy as np
from benchmarks.integrated import unseen as u
from benchmarks.integrated.analyse_test2 import measure

here = Path(__file__).resolve().parent
rows = lambda p: [json.loads(x) for x in (gzip.open(p, "rt") if str(p).endswith("gz") else open(p))]
new = {(r["p"], r["n"], r["s"]): r for r in rows(sys.argv[1])}
old = {(r["p"], r["n"], r["s"]): r for r in rows(here / "axes/runs/finish.jsonl.gz")}
best = {}
for r in [*new.values(), *old.values(), *rows(here / "pilots.jsonl.gz"), *rows(here / "test2.jsonl.gz")]:
    k = r["p"], r["n"]
    if r["p"].startswith("beam"):
        if r["best"] is not None: best[k] = min(best.get(k, np.inf), r["best"])
    elif r["p"] in (*u.CLASS_A, *u.CLASS_B): best[k] = u.build(*k).optimum
G = {"rotated sums": lambda p: p.endswith("_rotated"), "sums along the axes": lambda p: p in u.SUMS, "beams, peaks, clusters": lambda p: p.startswith(("beam", "peaks", "cluster"))}
gain = []
for g, f in G.items():
    K = [k for k in new if f(k[0])]
    a, b = (np.mean([measure(S[k], best[k[:2]])[:2] for k in K], axis=0) for S in (new, old))
    gain.append(a[0] - b[0])
    print(f"{g:24s}{len(K):4d} runs  new {a[0]:.1f} / {a[1]:.0f}  old {b[0]:.1f} / {b[1]:.0f}  difference {a[0]-b[0]:+.2f}   stopped early {sum(not new[k]['structure'] for k in K)}")
print("KEPT" if len(new) == 150 and gain[0] > -1 and gain[1] > -1 and gain[2] >= 2 else "REJECTED or incomplete")

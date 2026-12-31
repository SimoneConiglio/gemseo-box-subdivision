from __future__ import annotations

import collections
import glob
import json
import pathlib
import sys
from itertools import starmap

import bench
import numpy as np
from benchmarks.problems import PROBLEMS
from benchmarks.structure.compare_beam import screened

D = collections.defaultdict(dict)
for f in sys.argv[1:]:
    for r in map(json.loads, pathlib.Path(f).open()): D[r["v"]][r["p"], r["n"], r["s"]] = r


known = dict(screened())
for f in [*glob.glob("benchmarks/structure/beam/*.jsonl"), "benchmarks/release/confirmation2.jsonl"]:
    for r in map(json.loads, pathlib.Path(f).open()):
        k = (r["problem"], r.get("dim") or int(f.split("-")[-1][:2])); known[k] = min(known.get(k, 9e9), r["best"])
for v in D:
    for k, r in D[v].items(): known[k[:2]] = min(known.get(k[:2], 9e9), r["best"])


def hit(r):
    p, n = r["p"], r["n"]
    if p.startswith("beam"): t = known[p, n] + np.log(1.01)
    else: o = PROBLEMS[p].optimum(n); t = o + 1e-4 * max(1, abs(o))
    return next((c for c, v in r["h"] if v <= t), np.inf)


def opt(p, n): return known[p, n] if p.startswith("beam") else PROBLEMS[p].optimum(n)


REF = {}
for v in D:
    for k, r in D[v].items(): REF.setdefault(k[:2], []).append(r["h"][0][1])


def multi(r):
    """Mean area over the tolerances 1e-1 to 1e-4 of the gap closed from the first design."""
    o = opt(r["p"], r["n"]); g = np.median(REF[r["p"], r["n"]]) - o; a = []
    for t in (1e-1, 1e-2, 1e-3, 1e-4):
        c = next((c for c, v in r["h"] if v - o <= t * g), 2500); a.append(1 - c / 2500)
    return np.mean(a) * 100


B = 2500; seeds = lambda v: {k[2] for k in D[v]}
print(f"{'variant':60s} runs | analytic solved AUC | beams solved AUC | all solved AUC | median calls of solved")
for v in D:
    H = {k: hit(r) for k, r in D[v].items()}; out = []
    for fam in (0, 1, 2):
        h = np.array([c for k, c in H.items() if fam == 2 or k[0].startswith("beam") == bool(fam)])
        out.append((np.mean(h <= B) * 100, np.mean(np.clip(1 - h / B, 0, 1)) * 100) if len(h) else (0, 0))
    h = np.array(list(H.values())); A = [multi(r) for r in D[v].values()]; print(f"{v[-50:]:50s} {len(h):4d} multi {np.mean(A):5.1f} | " + " | ".join(starmap("{:5.1f}% {:5.1f}".format, out)) + " | %.0f" % (np.median(h[h <= B]) if (h <= B).any() else 0))
print("\nsolved per problem / mean calls (2500 if not)")
print(" " * 28 + " ".join(f"{v[-11:]:>11s}" for v in D))
for p, n in bench.P:
    print(f"{p:25s}{n:3d}" + " ".join("%4d %6.0f" % (sum(h <= B for h in x), np.mean(np.minimum(x, B))) if (x := [hit(r) for k, r in D[v].items() if k[:2] == (p, n)]) else " " * 11 for v in D))

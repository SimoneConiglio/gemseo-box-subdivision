"""Print the comparison of the solvers of the master in the trial."""
# ruff: noqa
import collections, glob, json, sys
import numpy as np
from scipy.stats import rankdata
sys.path[:0] = ["src", "."]
from benchmarks.problems import PROBLEMS

rows = [json.loads(l) for f in sys.argv[1:] or sorted(glob.glob("benchmarks/shards/masters/trial-*.jsonl")) for l in open(f)]
R = {(r["mode"], r["problem"], r["seed"]): r for r in rows}
modes = sorted({k[0] for k in R}); cells = sorted({k[1:] for k in R}); problems = sorted({c[0] for c in cells})
def optimum(p):
    q = PROBLEMS[p]
    return float(q.minimum(10)) if callable(getattr(q, "minimum", None)) else float(q.optimum(10))
G = {k: r["best"] - optimum(k[1]) for k, r in R.items()}
full = [c for c in cells if all((m, *c) in R for m in modes)]
ranks = collections.defaultdict(list)
for c in full:
    g = np.array([max(G[(m, *c)], 0) for m in modes])
    g = np.where(g <= 1e-6, 0, np.round(g, 6))
    for m, k in zip(modes, rankdata(g)): ranks[m].append(k)
print("runs", len(R), "cells with every solver", len(full))
print(f"{'solver':14}{'runs':>5}{'rank':>6}{'optimum':>9}{'boxes':>7}{'time':>7}  " + "".join(f"{p[:20]:>24}" for p in problems))
for m in sorted(modes, key=lambda m: np.mean(ranks[m] or [99])):
    K = [k for k in R if k[0] == m]
    ok = lambda k: G[k] <= 1e-4 * max(1, abs(optimum(k[1])))
    line = f"{m:14}{len(K):5}{np.mean(ranks[m] or [np.nan]):6.2f}{sum(map(ok, K)):9}{np.median([R[k].get('boxes', np.nan) for k in K]):7.0f}{np.median([R[k]['t'] for k in K]):7.0f}  "
    for p in problems:
        Q = [k for k in K if k[1] == p]
        line += f"{sum(map(ok, Q)):>10}/{len(Q)} {np.median([G[k] for k in Q]) if Q else np.nan:11.3g}"
    print(line)
print("early ends", {m: sum(R[k]["cost"] < 2300 for k in R if k[0] == m) for m in modes})

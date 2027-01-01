"""Means of the runs of ``oriented_run.py``: ``table.py <files>...``, next to the stored pilots."""
# ruff: noqa
import collections, glob, gzip, json, os, sys

import numpy as np

from benchmarks.integrated import unseen as u
from benchmarks.integrated.analyse_test2 import measure

here = os.path.dirname(os.path.abspath(__file__))
opener = lambda f: gzip.open(f, "rt") if f.endswith(".gz") else open(f)
stored = [json.loads(l) for f in ("pilots", "pilots_smt", "pilots_casmopolitan") for l in opener(f"{here}/../{f}.jsonl.gz")]
known = {}
for f in ("pilots", "pilots_smt", "pilots_casmopolitan", "test2", "test2_coordinate"):
    for l in opener(f"{here}/../{f}.jsonl.gz"):
        r = json.loads(l)
        if r["best"] is not None:
            known[r["p"], r["n"]] = min(known.get((r["p"], r["n"]), np.inf), r["best"])
runs = [json.loads(l) for f in sys.argv[1:] for l in opener(f)]
for r in runs:
    known[r["p"], r["n"]] = min(known[r["p"], r["n"]], r["best"] if r["best"] is not None else np.inf)
def best(k):
    o = np.nan if k[0].startswith("beam") else u.build(*k).optimum
    return known[k] if np.isnan(o) else o
S = collections.defaultdict(dict)
for r in runs: S[r["v"]][r["p"], r["n"], r["s"]] = (*measure(r, best((r["p"], r["n"])))[:2], r)
B = collections.defaultdict(dict)
for r in stored: B[r["v"][6:-4]][r["p"], r["n"], r["s"]] = measure(r, best((r["p"], r["n"])))[:2]
keys = sorted({(r["p"], r["n"]) for r in runs}, key=lambda k: ([*u.CLASS_A, *u.CLASS_B].index(k[0]), k[1]))
names = list(S)
print("area/solved; the last columns are stored runs along the axes\n" + " " * 23 + "".join(f"[{i + 1}]".rjust(18) for i in range(len(names))) + f"{'fitted axes':>14s}{'best other':>22s}{'uniform axes':>14s}")
total = collections.defaultdict(list)
for k in keys:
    line = f"{k[0]:18s}{k[1]:4d} "
    for v in names:
        q = [x for i, x in S[v].items() if i[:2] == k]
        if q:
            a = np.mean([x[:2] for x in q], axis=0); total[v].append(a)
            line += f"{a[0]:8.1f}/{a[1]:3.0f} ({len(q)})".rjust(18)
        else: line += " " * 18
    b = {v: np.mean([x for i, x in B[v].items() if i[:2] == k], axis=0) for v in B if any(i[:2] == k for i in B[v])}
    o = max((v for v in b if v != "fitted"), key=lambda v: tuple(b[v]))
    print(line + f"{b['fitted'][0]:10.1f}/{b['fitted'][1]:3.0f}{o:>14s}{b[o][0]:4.0f}/{b[o][1]:3.0f}{b['uniform'][0]:10.1f}/{b['uniform'][1]:3.0f}")
print("mean".ljust(23) + "".join((f"{np.mean(total[v],axis=0)[0]:8.1f}/{np.mean(total[v],axis=0)[1]:3.0f}" + f" [{len(total[v])}]").rjust(18) for v in names))
for v in names:
    R = [x[2] for x in S[v].values()]
    print(f"{v:28s} runs {len(R):3d} early {sum(r['used']<2500 and not x[1] for x in S[v].values() for r in x[2:])} turned {sum(r['turned'] for r in R)} farthest out {max(r['out'] for r in R):.1g} regions {np.mean([r['boxes'] for r in R]):.0f} descents {np.mean([r['rel'] for r in R]):.0f} planes {np.mean([np.mean(r['m']) for r in R]):.1f} MILP stopped {np.mean([r['limit'] for r in R]):.1f} s {np.mean([r['milp'] for r in R]):.0f} of {np.mean([r['t'] for r in R]):.0f}")
print("\nby family: runs, area, solved")
FAMILIES = {"rotated": u.CLASS_B[:4], "sums (A 1-5)": u.CLASS_A[:5], "weak coupling (A 6)": u.CLASS_A[5:], "peaks, clusters": u.CLASS_B[4:6], "beams": u.CLASS_B[6:]}
for label, ps in FAMILIES.items():
    if not any(k[0] in ps for k in keys): continue
    print(label)
    W = {f"[{i + 1}] {v}": S[v] for i, v in enumerate(names)} | {f"stored {v}": q for v, q in B.items()}
    rows = []
    for v, q in W.items():
        have = {i for i in q if i[0] in ps}
        if have and (v[0] == "[" or len(have) == max(len([i for i in b if i[0] in ps]) for b in B.values())):
            a = np.mean([q[i][:2] for i in have], axis=0)
            n10, n20 = ([q[i][1] for i in have if (i[1] > 10) == big] for big in (False, True))
            rows.append((a[0], f"  {v:45s}{len(have):4d}{a[0]:7.1f}{a[1]:7.1f}   solved in 10 / 20 variables {np.mean(n10) if n10 else np.nan:.0f} / {np.mean(n20) if n20 else np.nan:.0f}"))
    print("\n".join(r for _, r in sorted(rows, reverse=True)))

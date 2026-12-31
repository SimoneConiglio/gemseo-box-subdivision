"""bench.py <out> <seed0> <seed1> <variant>...   variant: a python kwargs string for oa2.run, or ref:<method>, or alg:<variant>."""
from __future__ import annotations

import json
import os
import pathlib
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

AN = ["ackley", "ackley_shifted", "griewank", "levy", "lunacek", "michalewicz", "rastrigin", "rastrigin_rotated", "rastrigin_shifted", "schwefel", "styblinski_tang", "styblinski_tang_rotated"]
P = [(p, n) for n in (10, 20) for p in AN] + [("beam_clamped_1.5", 10), ("beam_clamped_6", 10), ("beam_simple_3", 10), ("beam_simple_6", 10), ("beam_clamped_6", 20), ("beam_simple_1.5", 20), ("beam_simple_3", 20), ("beam_simple_6", 20)]


def one(v, name, n, seed):
    import dataclasses; import numpy as np; t = time.time(); extra = {}
    if v.startswith(("ref:", "alg:")):
        from benchmarks import problems, baselines; p = problems.PROBLEMS[name]; h = []; c = [0, np.inf]; of, gf = p.objective, p.gradient

        def f(x):
            c[0] += 1; y = float(of(x))
            if y < c[1]: c[1] = y; h.append((c[0], y))
            return y

        def g(x): c[0] += 1; return gf(x)
        q = dataclasses.replace(p, objective=f, gradient=g); problems.PROBLEMS[name] = q
        if v.startswith("ref:"): baselines.run(v[4:], q, n, seed, 2500)
        else:
            from benchmarks.release import algorithm as a
            a.old(name, n, seed) if v == "alg:old" else a.run(v[4:], name, n, seed)
        h = [k for k in h if k[0] <= 2500]
    else:
        import algorithm as oa2; p = oa2.Problem(name, n, 2500); r = oa2.run(p, seed, **eval(f"dict({v})")); h = r["h"]; extra = {"boxes": r["boxes"], "rel": r["rel"]}
    print("R " + json.dumps(dict(v=v, p=name, n=n, s=seed, best=h[-1][1], h=[(a, float(b)) for a, b in h], t=round(time.time() - t, 1), **extra)))


if __name__ == "__main__":
    if sys.argv[1] == "one": one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])); sys.exit()
    out, a, b, *V = sys.argv[1:]; done = {(r["v"], r["p"], r["n"], r["s"]) for r in map(json.loads, pathlib.Path(out).open())} if pathlib.Path(out).exists() else set()
    T = [(v, p, n, s) for s in range(int(a), int(b)) for v in V for p, n in P if (v, p, n, s) not in done]
    def go(t):
        try: q = subprocess.run([sys.executable, "-W", "ignore", __file__, "one", *map(str, t)], capture_output=True, text=True, timeout=1500)
        except subprocess.TimeoutExpired: print("TIMEOUT", t, flush=True); return
        l = [x[2:] for x in q.stdout.splitlines() if x.startswith("R ")]
        if l: pathlib.Path(out).open("a").write(l[0] + "\n")
        else: print("FAILED", t, q.stderr[-300:], flush=True)
    with ThreadPoolExecutor(int(os.environ.get("J", 4))) as e: list(e.map(go, T))
    print("DONE", len(T))

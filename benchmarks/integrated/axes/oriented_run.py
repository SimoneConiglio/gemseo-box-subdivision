"""Runs of ``oriented.py``: ``oriented_run.py <file> <variants> <problems> [seeds]``, resumed from the file.

A variant is ``pilot:directions:planes``: ``fitted``, ``uniform`` or ``gpseq``; ``axes`` or ``hess``
(the directions of ``axes_run.py``, 5 (n + 1) gradients counted); ``10`` equal intervals,
``wells`` for the planes of the profiles, ``wells+shape`` with the profile in the intervals too.
``one`` as the file prints a run. J is the number of runs at the same time.
"""
# ruff: noqa
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from contextlib import suppress

from benchmarks.integrated import unseen as u

ROTATED = [(p, n) for p in u.CLASS_B[:4] for n in (10, 20)]
BEAMS = [(p, n) for p in u.CLASS_B[6:] for n in (10, 20)]
CLASS_A = [(p, n) for p in u.CLASS_A for n in (10, 20)]
OTHERS = [("peaks", 10), ("peaks", 20), ("cluster", 9), ("cluster", 18)]
SETS = {"rotated": ROTATED, "beams": BEAMS, "A": CLASS_A, "others": OTHERS}


def function(name, n):
    """The value, the gradient, the bounds and the best value known."""
    if name.startswith("beam"):
        from benchmarks.problems import PROBLEMS

        u.register()
        p = PROBLEMS[name]
        return p.objective, p.gradient, 0.0, 1.0
    f = u.build(name, n)
    return lambda x: f(x)[0], lambda x: f(x)[1], *u._bounds(name)


def hessians(p, seed):
    """The directions of ``axes_run.py``, their gradients counted."""
    from axes_lib import jd, off

    n, w, rng, L = p.n, p.hi - p.lo, np.random.default_rng(seed + 10**6), []
    for _ in range(5):
        x, h = rng.uniform(p.lo, p.hi, n), 1e-5 * w
        g = p.g(x)
        H = np.array([(p.g(x + h * e) - g) / h for e in np.eye(n)])
        L.append((H + H.T) / 2)
    good = lambda L: [H for H in L if np.linalg.norm(H) > 1e-12]
    H, T = good(L[:3]), good(L[3:])
    if not H or not T:
        return np.eye(n)
    W = jd(H)
    a, b = off(W, T), off(np.eye(n), T)
    return W if a < 0.5 * b and b > 1e-6 else np.eye(n)


def one(variant, name, n, seed):
    import oriented as o
    import turning

    pilot, turn, planes = variant.split(":")
    p, t = o.Problem(*function(name, n), n), time.time()
    best = np.nan if name.startswith("beam") else u.build(name, n).optimum
    if best == best:
        p.target = best + 1e-4 * max(1, abs(best))
    number, ends = 0, ()
    with suppress(o.Stop):
        if turn == "hess":
            p.turn(hessians(p, seed))
            p.data.clear()
            number = 5
        elif turn == "seq":
            W, number, p.coupling = turning.hessians(p, seed)
            p.turn(W)
        elif turn == "traj":
            W, number, p.coupling, ends = turning.trajectories(p, seed)
            p.turn(W)
    spent = p.c
    rule = planes.split("+")
    s = o.run(pilot, p, seed, o.even(n, 10 if rule[0] == "wells" else int(rule[0])), adapt=rule[0] == "wells", shape="shape" in rule, probe="probe" in rule, gibbs="gibbs" in rule, finish="finish" in rule, ends=ends)
    f = None if name.startswith("beam") else u.build(name, n)
    true = float(np.abs(p.W @ f.rotation.T).max(1).min()) if hasattr(f, "rotation") else None
    solves = np.array([x[1] for x in s.log] or [0.0])
    row = dict(v=variant, p=name, n=n, s=seed, best=p.best, h=p.h, used=p.c, turned=p.turned, out=p.out, number=number, turning=spent, coupling=p.coupling, worst=true, boxes=len(s.Z), plans=s.plans, rel=len(s.rel), m=[int(k) for k in s.cuts.m], limit=sum(x[0] == 1 for x in s.log), milp=round(float(solves.sum()), 1), t=round(time.time() - t, 1))
    print("R " + json.dumps(row), flush=True)


def main():
    out, variants, problems = sys.argv[1], sys.argv[2].split(","), sys.argv[3]
    seeds = [int(x) for x in (sys.argv[4] if len(sys.argv) > 4 else "9401,9402,9403,9404,9405").split(",")]
    P = SETS[problems] if problems in SETS else [(a.split("/")[0], int(a.split("/")[1])) for a in problems.split(",")]
    done = set()
    if os.path.exists(out):
        done = {(r["v"], r["p"], r["n"], r["s"]) for r in map(json.loads, open(out))}
    todo = [(v, p, n, s) for s in seeds for v in variants for p, n in P if (v, p, n, s) not in done]

    def launch(task):
        c = [sys.executable, "-W", "ignore", __file__, "one", *map(str, task)]
        try:
            r = subprocess.run(c, capture_output=True, text=True, timeout=int(os.environ.get("LIMIT", "1800")))
        except subprocess.TimeoutExpired:
            print("TIMEOUT", task, flush=True)
            return
        rows = [x[2:] for x in r.stdout.splitlines() if x.startswith("R ")]
        if not rows:
            print("FAILED", task, r.stderr[-1500:], flush=True)
            return
        with open(out, "a") as f:
            f.write(rows[0] + "\n")

    with ThreadPoolExecutor(int(os.environ.get("J", "4"))) as pool:
        list(pool.map(launch, todo))
    print("DONE", len(todo))


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        main()

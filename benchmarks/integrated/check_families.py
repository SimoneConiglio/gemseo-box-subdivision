"""The checks of section 4 of ``PROTOCOL3.md``, before any method: gradients and optima."""
# ruff: noqa
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from benchmarks.integrated import families as F
from scipy.optimize import minimize


def check(run):
    name, n, seed = run
    f, rng = F.build(*run), np.random.default_rng(seed)
    w, worst = f.high - f.low, 0.0
    for _ in range(5):
        x = rng.uniform(f.low + 0.001 * w, f.high - 0.001 * w, n)
        g, h = f(x)[1], 1e-6 * w
        d = np.array([(f(x + h * e)[0] - f(x - h * e)[0]) / (2 * h) for e in np.eye(n)])
        worst = max(worst, np.linalg.norm(g - d) / max(np.linalg.norm(g), 1e-3 * abs(f(x)[0]) / w, 1e-9))
    # the optimum is attained in the domain, and nothing is below it
    at, low = np.nan, np.nan
    x = getattr(f, "solution", getattr(f, "place", None))
    if f.optimum == f.optimum and x is not None:
        at = f(x)[0] - f.optimum
        assert ((x >= f.low) & (x <= f.high)).all(), run
        low = np.inf
        for k in range(20):
            s = x + rng.normal(size=n) * w * 10 ** rng.uniform(-3, -0.5) if k % 2 else rng.uniform(f.low, f.high, n)
            r = minimize(f, np.clip(s, f.low, f.high), jac=True, method="L-BFGS-B", bounds=[(f.low, f.high)] * n)
            low = min(low, r.fun - f.optimum)
    # the functions of one variable are nowhere below their minimum, out of the interval too
    under = np.nan
    if isinstance(f, F.Sum):
        T = np.linspace(f.low - 4 * w, f.high + 4 * w, 40001)
        under = min((f.terms(np.full(n, t))[0] - f.minima).min() for t in T[::4])
    return run, worst, at, low, under


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        rows = list(pool.map(check, F.RUNS, chunksize=8))
    bad = 0
    for name in F.NAMES:
        q = np.array([r[1:] for r in rows if r[0][0] == name])
        line = [q[:, 0].max(), abs(q[:, 1]).max(), q[:, 2].min(), q[:, 3].min()]
        fail = line[0] > 1e-4 or line[1] > 1e-6 or line[2] < -1e-6 or line[3] < -1e-9
        bad += fail
        print(f"{name:18s} gradient {line[0]:.1e}  at the optimum {line[1]:.1e}  lowest found {line[2]:+.1e}  one variable {line[3]:+.1e}{'  FAILED' if fail else ''}")
    sys.exit(int(bad))

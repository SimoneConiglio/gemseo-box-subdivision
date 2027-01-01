"""Paired differences with the stored runs along the axes: ``compare.py <variant> <files>...``.

95 % intervals by a bootstrap over the problems, without correction: exploratory.
"""
# ruff: noqa
import sys

variant = sys.argv.pop(1)
import contextlib, io

with contextlib.redirect_stdout(io.StringIO()):
    from table import B, FAMILIES, S, np, u

rng = np.random.default_rng(0)
groups = {"class A": u.CLASS_A, "class B": u.CLASS_B, **FAMILIES}
for label, ps in groups.items():
    for other, q in B.items():
        if other not in ("fitted", "gpseq", "uniform", "rbfopt", "cmawm"): continue
        d = [np.mean([np.subtract(S[variant][k][:2], q[k]) for k in S[variant] if k[0] == p], axis=0) for p in ps if any(k[0] == p for k in S[variant])]
        if not d: continue
        d = np.array(d)
        lo, hi = np.percentile(d[rng.integers(len(d), size=(20000, len(d)))].mean(1), [2.5, 97.5], axis=0)
        print(f"{label:22s}{len(d):3d} problems, minus {other:8s} area {d.mean(0)[0]:+6.1f} [{lo[0]:+.1f}, {hi[0]:+.1f}]  solved {d.mean(0)[1]:+6.1f} [{lo[1]:+.1f}, {hi[1]:+.1f}]")

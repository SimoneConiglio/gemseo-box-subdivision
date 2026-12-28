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

"""Write the LaTeX tables of the results of the paper from the recorded runs.

Usage: PYTHONPATH=src:. python benchmarks/shards/masters/paper_tables.py <directory>
"""

# ruff: noqa
import glob, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata, wilcoxon

sys.path[:0] = ["src", "."]
from benchmarks.problems import PROBLEMS

OUT = Path(sys.argv[1])
OUT.mkdir(exist_ok=True, parents=True)
S = "benchmarks/shards/"
NAMES = {
    "rastrigin": "Rastrigin",
    "ackley": "Ackley",
    "styblinski_tang": "Styblinski--Tang",
    "griewank": "Griewank",
    "schwefel": "Schwefel",
    "levy": "Levy",
    "lunacek": "Lunacek",
    "michalewicz": "Michalewicz",
    "rastrigin_rotated": "rotated Rastrigin",
    "styblinski_tang_rotated": "rotated Styblinski--Tang",
    "rastrigin_shifted": "shifted Rastrigin",
    "ackley_shifted": "shifted Ackley",
    "griewank_shifted": "shifted Griewank",
    "styblinski_tang_shifted": "shifted Styblinski--Tang",
}


def optimum(p, d):
    q = PROBLEMS[p]
    return (
        float(q.minimum(d))
        if callable(getattr(q, "minimum", None))
        else float(q.optimum(d))
    )


def load(*patterns):
    """Return the gaps by method, problem and seed, and the times by method."""
    G, T = {}, {}
    for pattern in patterns:
        for f in sorted(glob.glob(S + pattern)):
            for r in map(json.loads, open(f)):
                m, d = r.get("mode", r.get("method")), r.get("dim", r.get("dimension"))
                assert (m, r["problem"], r["seed"]) not in G, (
                    f,
                    m,
                    r["problem"],
                    r["seed"],
                )
                G[m, r["problem"], r["seed"]] = r["best"] - optimum(r["problem"], d)
                T.setdefault(m, []).append(r.get("t", 0))
    return G, T


def reached(G, m, d, problems):
    return [
        sum(
            g <= 1e-4 * max(1, abs(optimum(p, d)))
            for (a, q, _), g in G.items()
            if a == m and q == p
        )
        for p in problems
    ]


def pvalue(G, a, H, b, p):
    seeds = [k[2] for k in G if k[:2] == (a, p) and (b, p, k[2]) in H]
    assert len(seeds) >= 19, (a, b, p, len(seeds))  # one run of MLSL was aborted
    x = np.array([G[a, p, s] - H[b, p, s] for s in seeds])
    x = np.where(abs(x) < 1e-6, 0, x)
    y = x[x != 0]
    return (
        (wilcoxon(x).pvalue, np.sign((rankdata(abs(y)) * np.sign(y)).sum()))
        if len(y)
        else (1.0, 0)
    )


def count(G, a, H, others, problems, family="pair"):
    """Return the functions significantly better and worse of a against each of the others."""
    V = {(b, p): pvalue(G, a, H, b, p) for b in others for p in problems}
    groups = (
        [[(b, p) for p in problems] for b in others] if family == "pair" else [list(V)]
    )
    adj = {}
    for g in groups:
        top = 0
        for i, k in enumerate(sorted(g, key=lambda k: V[k][0])):
            top = max(top, min(1, V[k][0] * (len(g) - i)))
            adj[k] = top
    return {
        b: tuple(
            sum(adj[b, p] < 0.05 and V[b, p][1] == s for p in problems) for s in (-1, 1)
        )
        for b in others
    }


def write(name, lines):
    (OUT / name).write_text("\n".join(lines) + "\n")
    print("==", name)
    print("\n".join(lines))


P12 = list(NAMES)[:12]
P10 = P12[:10]
bold = lambda v, best: rf"\textbf{{{v}}}" if v == best and v else str(v)

# Q1: masters
MASTERS = {
    "gpfull": "surrogate",
    "rbfopt": "RBFOpt",
    "smtint": "SMT, ordered intervals",
    "smtehh": "SMT, unordered intervals",
    "randomtr": "random, trust region",
    "nomad": "NOMAD",
    "oafull": "outer approximation",
    "uniform": "random",
}
D = {
    d: load(f"masters/full-{d}-*.jsonl", f"masters/smt-full-{d}-*.jsonl")
    for d in (10, 20)
}
rows = {m: [] for m in MASTERS}
for d, (G, T) in D.items():
    cells = [k[1:] for k in G if k[0] == "gpfull"]
    R = np.mean(
        [rankdata(np.round([max(G[(m, *c)], 0) for m in MASTERS], 6)) for c in cells], 0
    )
    for m, r in zip(MASTERS, R):
        w = lambda b: "---" if m == b else "{}/{}".format(*count(G, m, G, [b], P12)[b])
        rows[m] += [
            f"{r:.2f}",
            str(sum(reached(G, m, d, P12))),
            w("randomtr"),
            w("uniform"),
            f"{np.median(T[m]):.0f}",
        ]
write(
    "masters.tex",
    [f"{n} & " + " & ".join(rows[m]) + r" \\" for m, n in MASTERS.items()],
)
short = {d: {m: reached(G, m, d, P12) for m in MASTERS} for d, (G, _) in D.items()}
write(
    "masters-functions.tex",
    [
        NAMES[p]
        + " & "
        + " & ".join(
            bold(short[d][m][i], max(v[i] for v in short[d].values()))
            for d in (10, 20)
            for m in MASTERS
        )
        + r" \\"
        for i, p in enumerate(P12)
    ]
    + [
        r"\midrule",
        "total & "
        + " & ".join(str(sum(short[d][m])) for d in (10, 20) for m in MASTERS)
        + r" \\",
    ],
)

# Q2: numbers of intervals and BOwLS
B = {d: load(f"masters/bowls-full-{d}-*.jsonl")[0] for d in (10, 20)}
I = {
    (m, d): load(f"masters/intervals-{m}-{d}-*.jsonl")[0] if m != 10 else D[d][0]
    for m in (7, 10, 13)
    for d in (10, 20)
}
lines = []
for a in ("gpfull", "rbfopt", "randomtr", "oafull"):
    lines.append(
        MASTERS[a]
        + " & "
        + " & ".join(
            str(sum(reached(I[m, d], a, d, P12))) for d in (10, 20) for m in (7, 10, 13)
        )
        + r" \\"
    )
write(
    "intervals.tex",
    lines
    + [
        "BOwLS, "
        + n
        + " & "
        + " & ".join(
            rf"\multicolumn{{3}}{{c}}{{{sum(reached(B[d], b, d, P12))}}}"
            for d in (10, 20)
        )
        + r" \\"
        for b, n in (
            ("bowls-own-conv", "covariance of the surrogate"),
            ("bowls-iso-conv", "isotropic kernel"),
        )
    ],
)
lines = []
for b, n in (
    ("bowls-own-conv", "BOwLS, covariance of the surrogate"),
    ("bowls-iso-conv", "BOwLS, isotropic kernel"),
    ("randomtr", "random, trust region"),
    ("rbfopt", "RBFOpt"),
):
    lines.append(
        n
        + " & "
        + " & ".join(
            "{}/{}".format(
                *count(I[m, d], "gpfull", B[d] if b[0] == "b" else I[m, d], [b], P12)[b]
            )
            for d in (10, 20)
            for m in (7, 10, 13)
        )
        + r" \\"
    )
write("intervals-tests.tex", lines)

# Q1: corrections of the outer approximation
C = {
    "gpfull": "surrogate",
    "oalsqfull": "OA, least squares",
    "randomtr": "random, trust region",
    "oaselfull": "OA, selective equalities",
    "oafull": "OA, Hamming",
}
rows = {m: [] for m in C}
for d in (10, 20):
    G, _ = load(f"masters/full-{d}-*.jsonl", f"masters/corrections-{d}-*.jsonl")
    R = np.mean(
        [
            rankdata(np.round([max(G[(m, *k[1:])], 0) for m in C], 6))
            for k in G
            if k[0] == "gpfull"
        ],
        0,
    )
    early = {}
    for f in glob.glob(S + f"masters/full-{d}-*.jsonl") + glob.glob(
        S + f"masters/corrections-{d}-*.jsonl"
    ):
        for r in map(json.loads, open(f)):
            early[r["mode"]] = early.get(r["mode"], 0) + (r["cost"] < 2300)
    for m, r in zip(C, R):
        w = lambda b: "---" if m == b else "{}/{}".format(*count(G, m, G, [b], P12)[b])
        rows[m] += [
            f"{r:.2f}",
            str(sum(reached(G, m, d, P12))),
            str(early[m]),
            w("randomtr"),
            w("oafull"),
        ]
write(
    "corrections.tex", [f"{n} & " + " & ".join(rows[m]) + r" \\" for m, n in C.items()]
)

# Q3: global methods, one Holm family per dimension over the methods and the functions
NEW = "gp_cut_3_2_10_10"
METHODS = {
    "swept": "boxes, OA, two intervals",
    "dirmin": "DIRMIN",
    "dirmin_paired": "DIRMIN, no centre",
    "cmaes": "CMA-ES",
    "ipop_cmaes": "IPOP-CMA-ES",
    "multistart": "multistart, 50 starts",
    "multistart_10": "multistart, 10 starts",
    "mlsl": "MLSL",
    "tunneling": "tunneling",
    "turbo": "TuRBO-1",
    "direct": "DIRECT",
    "direct_global": "DIRECT, unbiased",
    "gekpls": "GEKPLS-EGO",
    "local": "single local run",
}
for tag, new, base, P in (
    ("global", "p3", "problems", P10),
    ("global-shifted", "s3", "shifted", list(NAMES)[10:14]),
):
    cols = {m: [] for m in [NEW, *METHODS]}
    for d in (10, 20):
        G = load(
            f"surrogate/{new}-{d}*.jsonl",
            *[f"{base}/{d}-{m}-*.jsonl" for m in METHODS if d == 10 or m != "gekpls"],
        )[0]
        here = [m for m in METHODS if any(k[0] == m for k in G)]
        c = count(G, NEW, G, here, P, "all")
        for m in cols:
            if m not in here and m != NEW:
                cols[m] += ["---"] * (len(P) + 2)
                continue
            r = reached(G, m, d, P)
            cols[m] += [
                *map(str, r),
                str(sum(r)),
                "" if m == NEW else "{}/{}".format(*c[m]),
            ]
    k = len(P) + 2
    for i, d in enumerate((10, 20)):
        write(
            f"{tag}-{d}.tex",
            [
                n + " & " + " & ".join(cols[m][i * k : (i + 1) * k]) + r" \\"
                for m, n in {NEW: "boxes, surrogate", **METHODS}.items()
                if cols[m][i * k] != "---"
            ],
        )

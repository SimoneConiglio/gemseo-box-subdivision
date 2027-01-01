"""The directions of the planes: from Hessians, or from the trajectories of a multistart."""
# ruff: noqa
import numpy as np
from axes_lib import off
from scipy.optimize import minimize


def jd(H, sweeps=100):
    """The orthogonal directions which make matrices as diagonal as possible together, as rows."""
    n = len(H[0])
    A = np.array([h / np.linalg.norm(h) for h in H])
    W = np.linalg.eigh(A[0])[1].T
    A = W @ A @ W.T
    for _ in range(sweeps):
        big = 0
        for p in range(n - 1):
            for q in range(p + 1, n):
                a, b = A[:, p, p] - A[:, q, q], 2 * A[:, p, q]
                u, v = a @ a - b @ b, 2 * (a @ b)
                t = 0.25 * np.arctan2(v, u) if u or v else 0.0
                if abs(t) < 1e-12:
                    continue
                big = max(big, abs(t))
                R = np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])
                W[[p, q]] = R @ W[[p, q]]
                A[:, [p, q]] = R @ A[:, [p, q]]
                A[:, :, [p, q]] = A[:, :, [p, q]] @ R.T
        if big < 1e-9:
            break
    return W


def mixed(D):
    """The groups of directions whose curvatures, in the columns of D, are the same everywhere."""
    near = ((D[:, :, None] - D[:, None]) ** 2).sum(0) < 1e-6
    groups, left = [], set(range(D.shape[1]))
    while left:
        group, todo = set(), [min(left)]
        while todo:
            q = todo.pop()
            if q not in group:
                group.add(q)
                todo += list(np.flatnonzero(near[q]))
        left -= group
        groups.append(sorted(group))
    return [g for g in groups if len(g) > 1]


def curvature(p, x, V):
    """The second derivatives at x along the rows of V, by differences of gradients."""
    h = 1e-5 * (p.hi - p.lo)
    g = p.g(x)
    kept, M = len(p.data), []
    for v in V:
        s = -h if ((x + h * v > p.hi) | (x + h * v < p.lo)).any() else h
        M.append((p.g(x + s * v) - g) @ V.T / s)
    del p.data[kept:]  # the differences carry nothing more on the profiles
    M = np.array(M)
    return (M + M.T) / 2


def hessians(p, seed, most=5, early=False):
    """The directions which diagonalize Hessians, taken until the last one confirms the others.

    The axes are kept if the Hessians are diagonal there, or if four Hessians do not halve the
    coupling of the last one. Directions of the same curvature in all of them, such as two
    straight parts of profiles, are told apart by differences along these directions only.
    Returns the directions, the number of Hessians and the coupling left, on the last one.
    With ``early`` the directions are None if those of the first Hessian leave more than half of
    the coupling of the second one (section 3 of ``PROTOCOL3.md``).
    """
    n, rng, H = p.n, np.random.default_rng(seed + 10**6), []
    I, inside = np.eye(n), lambda: rng.uniform(p.lo + 2e-5 * (p.hi - p.lo), p.hi - 2e-5 * (p.hi - p.lo), n)
    for k in range(1, most + 1):
        M = curvature(p, inside(), I)
        if np.linalg.norm(M) > 1e-12:
            H.append(M)
        if len(H) < 2:
            continue
        b, last = off(I, H[-1:]), H[-1] / np.linalg.norm(H[-1])
        if off(I, H) < 1e-6:
            return I, k, 0.0
        if len(H) < 3:
            a = off(np.linalg.eigh(H[0])[1].T, H[1:])
            if early and a > 1e-3 and a >= 0.5 * b:
                return None, k, b
            continue
        W = jd(H[:-1])
        groups = mixed(np.array([np.diag(W @ h @ W.T) / np.linalg.norm(h) for h in H[:-1]]))
        T = W @ last @ W.T
        for g in groups:
            T[np.ix_(g, g)] = np.diag(np.diag(T)[g])
        a = 1 - (np.diag(T) ** 2).sum() / (T**2).sum()
        if a < 1e-3 * b or k == most:
            break
        if len(H) >= 4 and a > 0.5 * b:
            return I, k, b
    if len(H) < 3 or a > 0.5 * b:
        return I, k, 1.0 if len(H) < 2 else b
    W = jd(H)
    for g in mixed(np.array([np.diag(W @ h @ W.T) / np.linalg.norm(h) for h in H])):
        B = []
        for _ in range(20):
            M = curvature(p, inside(), W[g])
            if np.linalg.norm(M) > 1e-6 * max(np.linalg.norm(h) for h in H):
                B.append(M)
                R = jd(B)
                if not mixed(np.array([np.diag(R @ m @ R.T) / np.linalg.norm(m) for m in B])):
                    W[g] = R @ W[g]
                    break
    return W, k, a


def secants(L, near):
    """The steps and the changes of the gradient at the end of a descent, where the curvature is constant."""
    X, G = (np.array(q) for q in zip(*L))
    i = np.flatnonzero(np.linalg.norm(X - X[-1], axis=1) < near)
    S, Y = X[i[:-1]] - X[i[1:]], G[i[:-1]] - G[i[1:]]
    k = np.linalg.norm(S, axis=1) > 1e-7 * near
    k &= np.linalg.norm(Y, axis=1) > 0
    u = np.linalg.norm(Y[k], axis=1)[:, None]
    return S[k] / u, Y[k] / u


def misfit(W, P):
    """What the secants keep unexplained by one curvature per direction and per descent."""
    return sum(((Y @ W.T) ** 2).sum() - ((S @ W.T * (Y @ W.T)).sum(0) ** 2 / (((S @ W.T) ** 2).sum(0) + 1e-300)).sum() for S, Y in P)


def refine(W, P, sweeps=40):
    """Reduce the misfit by rotations of two directions at a time."""
    n, W = len(W), W.copy()
    A, B, C = (np.array([W @ q.T @ r @ W.T for q, r in Q]) for Q in ([(S, S) for S, Y in P], [(Y, Y) for S, Y in P], P))
    for it in range(sweeps):
        ts = np.linspace(-np.pi / 4, np.pi / 4, 33) if it < 4 else np.linspace(-1, 1, 17) * 0.4 * 0.7 ** (it - 4)
        c, s = np.cos(ts), np.sin(ts)
        for p in range(n):
            for q in range(p):
                d = lambda M, a, b: np.outer(M[:, p, p], a * a) + np.outer(M[:, p, q] + M[:, q, p], a * b) + np.outer(M[:, q, q], b * b)
                v = (d(B, c, s) - d(C, c, s) ** 2 / (d(A, c, s) + 1e-300) + d(B, -s, c) - d(C, -s, c) ** 2 / (d(A, -s, c) + 1e-300)).sum(0)
                k = int(v.argmin())
                if k == len(ts) // 2:
                    continue
                R = np.array([[c[k], s[k]], [-s[k], c[k]]])
                W[[p, q]] = R @ W[[p, q]]
                for M in (A, B, C):
                    M[:, [p, q]] = R @ M[:, [p, q]]
                    M[:, :, [p, q]] = M[:, :, [p, q]] @ R.T
    return W


def start(P, n):
    """The directions which diagonalize the Hessians of least change which fit the secants."""
    Q = []
    for S, Y in P:
        H = np.eye(n) * abs((S * Y).sum() / (S * S).sum())
        for _ in range(50):
            for s, y in zip(S, Y):
                r, q = y - H @ s, s @ s
                H = H + (np.outer(r, s) + np.outer(s, r)) / q - (r @ s) * np.outer(s, s) / q / q
        Q.append(H)
    return jd(Q)


def trajectories(p, seed, share=0.25):
    """The directions which fit the ends of the descents of a multistart, all of it kept.

    A descent is added until the last one confirms the directions of the others, within a share
    of the budget. Returns the directions, the number of descents and their solutions.
    """
    n, rng, P, ends = p.n, np.random.default_rng(seed + 10**6), [], []
    width, I, best = p.hi - p.lo, np.eye(n), (INF := np.inf)
    while p.c < share * p.budget:
        p.group += 1
        L, x0 = [], rng.uniform(p.lo, p.hi, n)
        def grad(q):
            x = np.clip(q * width, p.lo, p.hi)
            L.append((x, p.g(x)))
            return width * L[-1][1]
        r = minimize(lambda q: p.f(np.clip(q * width, p.lo, p.hi)), x0 / width, jac=grad, method="SLSQP", bounds=[(p.lo / width, p.hi / width)] * n, options=dict(maxiter=1000, ftol=1e-12))
        ends.append((float(r.fun), np.clip(r.x * width, p.lo, p.hi)))
        Q = secants(L, 0.01 * width)
        if len(Q[0]) < 2:
            continue
        P.append(Q)
        if len(P) > 3:
            W = refine(start(P[:-1], n), P[:-1])
            if misfit(W, P[-1:]) < 0.1 * misfit(I, P[-1:]):
                return refine(W, P), len(ends), misfit(W, P[-1:]) / misfit(I, P[-1:]), ends
    return I, len(ends), 1.0, ends

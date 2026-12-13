from itertools import combinations_with_replacement as CWR

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import block_diag, csr_matrix, hstack, vstack

from highlp import case, grid, rank1


def orbit_lp(
    K,
    n,
    q,
    a=-1,
    b=1,
    N=192,
    half=False,
    lim=3,
    dist=2,
    other=(-1, 1),
    pr=False,
    res=False,
    reg=5e-8,
    details=False,
):
    d, ix, p = case(K, n, q, half)
    D = len(d) - 1

    def ids(a):
        _, iv = np.unique(np.minimum(a, a[::-1, ::-1]), return_inverse=True)
        return iv.reshape(D, D)

    v = np.arange(D**2).reshape(D, D)
    s = ids(np.minimum(v, v.T))
    u = ids(v)
    l = n - dist
    if l == 0:
        groups = [(s, 0, dist, 0, dist, a, b)]
        X = ix
        pay = p
    else:
        A = np.array(list(CWR(range(D), dist)))
        B = np.array(list(CWR(range(D), l)))
        X = np.column_stack([np.repeat(A, len(B), axis=0), np.tile(B, (len(A), 1))])
        key = lambda y: np.sum(y * np.power(D, np.arange(n - 1, -1, -1)), axis=1)
        pay = p[np.searchsorted(key(ix), key(np.sort(X, axis=1)))]
        groups = [(s, 0, dist, 0, dist, a, b), (u, 0, dist, dist, n, *other)]
        if l >= 2:
            groups.append((s, dist, n, dist, n, *other))
    rho, ms = grid(d, v, N, 16)

    def build(gr):
        iv, st, ed, st1, ed1, r0, r1 = gr
        I, J = np.array([(i, j) for i in range(st, ed) for j in range(st1, ed1) if i < j]).T
        inds = iv[X[:, I], X[:, J]]
        col = iv.max() + 1
        g = csr_matrix(
            (np.full(inds.size, 1 / len(I)), inds.ravel(), np.arange(0, inds.size + 1, len(I))),
            (len(X), col),
        )
        g.sum_duplicates()
        idx = (rho >= r0 - 1e-12) & (rho <= r1 + 1e-12)
        mom = np.array([np.bincount(iv.ravel(), m, minlength=col) for m in ms[idx]])
        return g, mom, rho[idx]

    rlist = [build(t) for t in groups]
    k = len(groups)
    mat = hstack([g for g, _, _ in rlist], format="csr")
    m = mat.shape[1]
    obj = np.r_[np.full(m, reg), np.ones(k)]
    I = block_diag([-np.ones((len(c), 1)) for g, c, r in rlist])
    F = hstack([block_diag([c for g, c, r in rlist]), I], format="csr")
    init = np.r_[
        tuple(
            np.r_[np.arange(0, len(c), max(len(c) // 20, 1)), len(c) - 1]
            + sum(len(x[1]) for x in rlist[:j])
            for j, (g, c, r) in enumerate(rlist)
        )
    ]
    init = np.unique(init)
    active = (
        np.arange(len(X))
        if len(X) < 4000
        else np.unique(
            np.r_[
                np.random.default_rng(22).choice(len(X), 1300),
                np.arange(0, len(X), max(3, len(X) // 400)),
            ]
        )
    )
    for it in range(150):
        con = vstack([hstack([-mat[active], csr_matrix((len(active), k))]), F[init]], format="csr")
        sols = linprog(
            obj,
            con,
            np.r_[-pay[active], np.zeros(len(init))],
            bounds=[(-lim, lim)] * m + [(None, None)] * k,
            method="highs",
            options={"dual_feasibility_tolerance": 1e-8, "primal_feasibility_tolerance": 1e-8},
        )
        if not sols.success:
            raise ValueError(sols.message)
        w = sols.x[:m]
        T = sols.x[m:]
        t = T.sum()
        un = pay - mat @ w
        bad = np.where(un > 1e-7)[0]
        chk = F @ sols.x
        new = np.where(chk > 1e-7)[0]
        if len(bad) == len(new) == 0:
            break
        if len(bad) > 330:
            bad = np.argpartition(-un, 330)[:330]
        active = np.union1d(active, bad)
        init = np.union1d(init, new)
    if pr:
        print(
            K,
            n,
            q,
            len(X),
            a,
            b,
            round(t, 7),
            round(rank1(K, q), 7),
            round(abs(w).max(), 2),
            it,
            len(active),
            flush=True,
        )
    if details:
        j = 0
        vals = np.zeros(F.shape[0])
        vals[init] = -sols.ineqlin.marginals[len(active) :]
        for g, c, r in rlist:
            print(
                [
                    (round(float(i), 4), round(float(y), 4))
                    for i, y in zip(r, vals[j : j + len(r)])
                    if y > 1e-4
                ]
            )
            j += len(c)
    if res:
        start = 0
        out = []
        for group in groups:
            iv = group[0]
            out.append(w[start + iv])
            start += iv.max() + 1
        return t, T, out
    return t

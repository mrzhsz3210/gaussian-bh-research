"""Rational proof that a list of tagged quadruple prices bounds the graph average."""

from functools import lru_cache
from itertools import (
    combinations,
    permutations,
    product,
)
from itertools import combinations_with_replacement as tuples

import numpy as np

L = 10**6
ROOT = 10**5


def up(x, n):
    return -((-x) // n)


@lru_cache(None)
def cases():
    edges = list(combinations(range(4), 2))
    perm = list(permutations(range(4)))
    reorder = [
        [edges.index(tuple(sorted((v[i], v[j])))) for i, j in edges] for v in perm
    ]
    seen = set()
    gs = []
    for e in product(range(4), repeat=6):
        if e in seen:
            continue
        g = np.zeros((4, 4), np.int64)
        for (a, b), c in zip(edges, e):
            g[a, b] = g[b, a] = c
        gs.append(g)
        for p in reorder:
            seen.add(tuple(e[i] for i in p))
    assert len(gs) == 276 and len(seen) == 4**6
    gs = np.array(gs)
    ranks = list(tuples(range(4), 3))
    tri = np.zeros((len(gs), 20, 20), np.int64)
    for g, p in zip(gs, tri):
        for i, j, k in combinations(range(4), 3):
            h = 6 - i - j - k
            main = ranks.index(tuple(sorted([g[i, j], g[i, k], g[j, k]])))
            ext = ranks.index(tuple(sorted(g[h, u] for u in (i, j, k))))
            p[main, ext] += 1
    assert np.all(tri.sum(axis=(1, 2)) == 4)
    return gs, tri


def forms(k, gs):
    # 24 ordered embeddings, numerator of the moment matrix of each type.
    n = len(gs)
    same = np.arange(n)

    def make(r, bond):
        m = 4**r
        G = np.zeros((n, m, m), np.int64)
        for p in permutations(range(4), r + 2):

            def tag(x, p=p):
                return sum(gs[:, i, x] * 4**j for j, i in enumerate(p[:r]))

            w = np.ones(n, np.int64) if r == 1 else (gs[:, p[0], p[1]] == bond)
            i, j = tag(p[-2]), tag(p[-1])
            np.add.at(G, (same, i, j), w * (k - r - 1))
            np.add.at(G, (same, i, i), w)
        assert np.array_equal(G, G.transpose((0, 2, 1)))
        return G

    ans = [make(1, 0)] + [make(2, b) for b in range(4)]
    assert np.all(ans[0].sum(axis=(1, 2)) == 24 * (k - 1))
    assert np.all(sum(ans[1:]).sum(axis=(1, 2)) == 24 * (k - 2))
    return ans


def stamp(result):
    _opt, slopes, mat = result
    assert slopes.min() > -1.0e-5

    def root(G):
        d, v = np.linalg.eigh(G)
        return (
            np.rint(np.sqrt(d.clip(min=0))[:, None] * v.T * ROOT)
            .astype("int64")
            .tolist()
        )

    return [
        np.rint(slopes.clip(min=0) * L).astype("int64").tolist(),
        [root(g) for g in mat],
    ]


@lru_cache(None)
def tops():
    gs, _tri = cases()
    names = list(tuples(range(4), 3))
    out = []
    for t, g in enumerate(gs):
        faces = []
        for s in range(4):
            f = [i for i in range(4) if i != s]
            faces.append(
                (
                    names.index(tuple(sorted(g[i, j] for i, j in combinations(f, 2)))),
                    names.index(tuple(sorted(g[u, s] for u in f))),
                )
            )
        for i, j in combinations(range(4), 2):
            if g[i, j] != 0:
                continue
            row = [faces[s] for s in range(4) if s != i and s != j] + [
                faces[i],
                faces[j],
            ]
            out.append((t, row))
    return out


def matrix(k, cert):
    gs, _A = cases()
    roots = cert[1]
    M = forms(k, gs)
    total = np.zeros(len(gs), np.int64)
    assert len(roots) == 5
    for a, (v, g) in enumerate(zip(roots, M)):
        U = np.array(v, dtype=np.int64)
        assert U.shape == (g.shape[1], g.shape[2])
        assert np.max(np.abs(U)) <= 50 * ROOT
        mat = U.T @ U
        den = 6 * (k - (1 if a == 0 else 2)) * (ROOT**2 // L)
        assert int(np.max(np.abs(mat))) * 24 * k < 2**63
        term = (g * mat[None, :, :]).sum(axis=(1, 2))
        total += up(term, den)
    return total


def check(k, proj, cost, cert, verbose=False):
    price, lo = cost
    gs, _A = cases()
    mu = np.asarray(cert[0], dtype=np.int64)
    m, n, d = price.shape
    assert m == 4 and n == 13 and proj.shape == (2, 13, 20)
    assert np.all((0 <= proj) & (proj <= L))
    assert lo.shape == (10, 14) and lo.max() < 20 * L and lo.min() >= 0
    assert 0 <= price.min() and price.max() < 20 * L
    assert mu.shape == (m, n) and mu.min() >= 0 and mu.max() < 50 * L
    step = np.minimum(d - 1, np.arange(1, d + 1))
    H = price + up(mu[:, :, None] * step, d - 1)
    fail = L - proj[[0, 1, 1, 1]]
    bonus = (mu[:, :, None] * (k - 3) * fail) // ((k - 2) * L)
    fees = np.zeros((20, 14, 20), np.int64)
    fees[:10] = lo[:, :, None]
    fees[:4, :13] = np.maximum(fees[:4, :13], H.max(axis=2)[:, :, None] - bonus)
    fee = np.maximum.accumulate(fees, axis=1)
    charge = np.zeros(len(gs), np.int64)
    for g, row in tops():
        v = sum((fees if t < 2 else fee)[i, :, h] for t, (i, h) in enumerate(row))
        charge[g] = max(charge[g], v.max())
    total = charge + matrix(k, cert)
    i = int(total.argmax())
    if verbose:
        print("proof max", int(total[i]), "total", total[i] / (4 * L), "graph", i)
    return int(total[i])

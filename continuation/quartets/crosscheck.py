"""Finite consistency tests, independent of the integration and optimizer.

A bin number z counts as passing rank j exactly when z <= j. These tests
compare formulas to direct sorting, direct counting, or rational regression.
They are diagnostics and do not replace the general arguments.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, perm

import numpy as np

from verify import FIRST, LAST, graphs, layers


def rank(p):
    return max((j for j, z in enumerate(sorted(p), 1) if z <= j), default=0)


def jumps():
    count = 0
    for k in range(2, 10):
        for rest in combinations_with_replacement(range(1, k + 2), k - 2):
            ell = rank([0, 0, *rest])
            m = rank([0, k + 1, *rest])
            assert 1 <= m < ell
            assert sum(z <= ell for z in rest) == ell - 2
            assert rank([0, ell, *rest]) == ell
            assert rank([0, ell + 1, *rest]) == m
            for z in range(1, k + 2):
                assert rank([0, z, *rest]) == (ell if z <= ell else m)
            count += 1
    print("PASS sorted jump configurations", count)


def band():
    # v and u below are numerators with common denominator B.
    count = 0
    B = 16
    for ell in range(2, 87):
        for C in range(1, ell):
            for u in range(B):
                m = C if C * B >= ell * u else 1
                for v in range(u + 1):
                    left = (min(m * B, ell * v) - m * v) * (ell * B - max(ell * u, B))
                    right = (ell - C) * (min(B, ell * v) - v) * m * B
                    assert left <= right
                    count += 1
    print("PASS rational band bounds", count)


def pairs():
    count = 0
    for k in range(FIRST, LAST + 1):
        r, n = layers.parameter(k)
        m, u = divmod(k - n * r - 1, r)
        u += 1
        cuts = [n + t * r for t in range(m + 1)] + [k - (r - 1) * n]
        B = cuts[-1]
        top = B + n
        slots = [m + (h < u) for h in range(r)]
        assert n > max(slots) - 1 and sum(slots) + r * n == k
        types = set()
        for i, j in permutations(range(r), 2):
            key = slots[i], slots[j]
            if key in types:
                continue
            types.add(key)
            start = top - slots[j]
            for v, z in product(range(B + 1, top + 1), range(1, top + 1)):
                if v <= start:
                    if z > start:
                        continue
                elif not (cuts[v - start - 1] < z <= v):
                    continue
                bins = [k + 1] * r
                bins[i], bins[j] = v, z
                p = []
                for b, M in zip(bins, slots):
                    p.extend([b] * n)
                    p.extend(cuts[t + 1] if b > cuts[t] else k + 1 for t in range(M))
                assert len(p) == k
                R = rank(p)
                assert max(v, z, start) <= R <= top
                assert [h for h, b in enumerate(bins) if b <= R] == sorted([i, j])
                count += 1
    print("PASS double-group sorting by ordered group types", count)


def matrices():
    # The full graph calculation uses direct label counts, with replacement.
    def direct(g, r, b):
        M = np.zeros((4**r, 4**r), dtype=np.int64)
        for a in permutations(range(len(g)), r):
            if r == 2 and g[a] != b:
                continue
            v = np.zeros(4**r, dtype=np.int64)
            for x in range(len(g)):
                if x in a:
                    continue
                code = int(g[a[0], x]) + (4 * int(g[a[1], x]) if r == 2 else 0)
                v[code] += 1
            M += np.outer(v, v)
        return M

    count = 0
    rng = np.random.default_rng(3561)
    for k in range(4, 11):
        if k == 4:
            batch = graphs.cases()[0]
        else:
            a = np.triu(rng.integers(4, size=(12, k, k), dtype=np.int64), k=1)
            batch = a + a.transpose(0, 2, 1)
        faces = np.array(
            [g[np.ix_(v, v)] for g in batch for v in combinations(range(k), 4)]
        )
        for idx, M in enumerate(graphs.forms(k, faces)):
            r = 1 if idx == 0 else 2
            totals = M.reshape(len(batch), comb(k, 4), 4**r, 4**r).sum(axis=1)
            for g, H in zip(batch, totals):
                expected = direct(g, r, idx - 1)
                assert np.array_equal(
                    H * perm(k, r) * (k - r), expected * 24 * comb(k, 4)
                )
                count += 1
    print("PASS direct vs induced moment matrices", count)


def regression():
    count = 0
    grid = [F(j, 8) for j in range(8, 25)]
    for c, x in combinations_with_replacement(grid, 2):
        pc, px = (c + 1 / c) / 2, (x + 1 / x) / 2
        g, B, V = (c - 1 / c) / 2, (x - c) / 2, (1 + 1 / (x * c)) / 2
        r, s = (x * x - 1) / (x * x + 1), (c * c - 1) / (c * c + 1)
        for j in range(1, 17):
            u = F(j, 16)
            e = u * u
            b = r * s + (1 - e) / ((1 + e) * px * pc)
            for R, S, P, A, M, M2, J in [
                (
                    r,
                    s,
                    pc,
                    e * c - (1 - e) * B,
                    e * g - (1 - e) * B * V,
                    -(1 - e) * px / 2,
                    (1 + e) * pc / 4,
                ),
                (
                    s,
                    r,
                    px,
                    e * c + (1 + e) * B,
                    e * g + (1 + e) * B * V,
                    -(1 - e) * pc / 2,
                    (1 + e) * px / 4,
                ),
            ]:
                sigma = 2 * u / ((1 + e) * P)
                den = 1 - R * R
                assert sigma**2 == 1 - (b * b + S * S - 2 * R * S * b) / den
                assert A == u * (1 - (b - S) / (1 - R)) / sigma
                assert M == -u * (R * b - S) / (den * sigma)
                assert M2 == -u * (b - R * S) / (den * sigma)
                assert J == u / (2 * sigma)
                count += 1
    print("PASS rational regressions in both directions", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    jumps()
    band()
    pairs()
    matrices()
    regression()

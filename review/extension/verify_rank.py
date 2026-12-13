"""Exact rank-one dynamic program on every interval of q, and three-null replication."""

import math
from fractions import Fraction as F
from itertools import product

import numpy as np


def peak(k, n, a, d, q):
    # U with a true copies, 1-U with n-a copies. d nondecreasing alternatives.
    m = k - n
    g = [j * q / k for j in range(k + 1)]
    cuts = sorted(set(g + [1 - x for x in g]))
    scale = math.lcm(*range(1, k + 1))
    den = math.lcm(*(x.denominator for x in cuts))
    step = np.arange(1, k + 1, dtype=np.int64)
    dims = (k + 1,) * m
    st = np.array(list(product(range(1, k + 2), repeat=m)), dtype=np.int64)
    if m:
        st[:, d:] = k + 2 - st[:, d:]
    alts = (st[:, :, None] <= step[None, None, :]).sum(axis=1)
    vals = np.zeros(dims, dtype=np.int64)
    for u, v in zip(cuts, cuts[1:]):
        t = (u + v) / 2
        truth = np.array(
            [a * int(t <= b) + (n - a) * int(1 - t <= b) for b in g[1:]], dtype=np.int64
        )
        R = np.max(np.where(alts + truth >= step, step, 0), axis=1)
        score = np.r_[0, truth][R] * (scale // np.maximum(1, R))
        vals = vals + int((v - u) * den) * score.reshape(dims)
        for j in range(m):
            vals = np.maximum.accumulate(vals, axis=j)
    return F(int(vals.max()), scale * den)


def require(t, m):
    if not t:
        raise ArithmeticError(m)


def check_replication(k):
    # For 3 true nulls and k>=7, randomize the copies (1,1,k-2) and (2,2,k-4).
    # A sum of copies on j chosen positions must reach r with probability >= j/r.
    mixes = [((1, 1, k - 2), F(3, 4)), ((2, 2, k - 4), F(1, 4))]
    from itertools import permutations

    for j in (1, 2, 3):
        for r in range(j, j + k - 3 + 1):
            prob = sum(
                weight * F(sum(sum(v[:j]) >= r for v in permutations(shape)), 6)
                for shape, weight in mixes
            )
            require(prob >= F(j, r), (k, j, r, prob))


def allnull(k, q):
    return min(1, q + max(0, 2 * q - 1), q * (k + k // 2) / k)


def run():
    for k in range(7, 101):
        check_replication(k)
    print("PASS replication, K=7 through 100, with the symbolic argument in the note.")
    for k in range(4, 8):
        for j in range(2 * k, k + k // 2 - 1, -1):
            q = F(k, j)
            base = max(peak(k, k, a, 0, q) for a in range(k // 2 + 1))
            require(base == allnull(k, q), ("null formula", k, q, base))
            best = max(
                (peak(k, n, a, d, q), n, a, d)
                for n in range(3, k)
                for a in range(n // 2 + 1)
                for d in range(k - n + 1)
            )
            require(best[0] <= base, ("rank one", k, q, best))
            print(
                "K",
                k,
                "q",
                q,
                "global",
                base,
                "best mixed for n>=3",
                best[0],
                "gap",
                base - best[0],
            )
    orig = peak(8, 6, 3, 1, F(1, 2))
    require(orig == F(21, 40), "Lyu-Wang benchmark")
    print("PASS rank-one DP and K=8 benchmark.")


if __name__ == "__main__":
    run()

"""Seven hypotheses, nonpositive correlations between distinct representatives.

Depends on the singleton, two-group and rotation bounds. See families.md.
Only the remaining multiplicity patterns are listed below.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, pairwise, product

import numpy as np
from flint import arb, ctx

from costgrid import S, dual, fees, z
from nonpositive import OFFSET, SLOPE
from seven_upper import Bank, cdf, ceil, real
from turns import charge, curve
from two_groups import prices

PATTERNS = [
    (1, 1, 2),
    (1, 1, 1, 2),
    (1, 1, 3),
    (1, 1, 1, 1, 2),
    (1, 1, 1, 3),
    (1, 1, 2, 2),
    (1, 1, 4),
    (1, 2, 3),
    (2, 2, 2),
]
ACTIVE = range(1, 8)


def vertices(s, m, p):
    ranks = range(s + 1, s + m + 1)
    peaks = [F(s * (r - s), r) for r in ranks]
    cuts = {F(s * (r - k), r) for r in ranks for k in range(s, r + 1)}
    if p == 1:
        return [(u,) for u in sorted(cuts)]
    lines = {(a / b, F(0)) for a, b in product(peaks, repeat=2)}
    lines.update((F(i, j), s * (1 - F(i, j))) for i, j in product(ranks, repeat=2))
    lines.update((F(0), j) for j in cuts)
    pts = {(x, k * x + d) for x in cuts for k, d in lines}
    for (a, b), (c, d) in combinations(lines, 2):
        if a != c:
            x = (d - b) / (a - c)
            pts.add((x, a * x + b))
    return sorted((x, y) for x, y in pts if 0 <= x <= y <= max(peaks))


def path(s, m, cost):
    p = len(cost)
    end = s + m
    ranks = range(s + 1, end + 1)
    nodes = {F(0)} | set(map(F, range(s, end + 1)))
    for c, r in product(cost, ranks):
        if c <= F(s * (r - s), r):
            nodes.update((c * r / (r - s), r * (1 - c / s)))
    states = list(product(range(m + 1), repeat=m))
    rank = {}
    for state in states:
        r = s
        for k in ranks:
            count = sum(x >= end + 1 - k for x in state[:p]) + sum(
                x < k - s for x in state[p:]
            )
            if count + s >= k:
                r = k
        rank[state] = r
    dp = {st: F(0) for st in states}
    for t, u in pairwise(sorted(nodes)):
        for st in states:
            for j, num in enumerate(st):
                if not num:
                    continue
                if j < p and charge(s, t, end + 1 - num) > cost[j]:
                    continue
                prev = st[:j] + (num - 1,) + st[j + 1 :]
                dp[st] = max(dp[st], dp[prev])
        for st in states:
            if u <= rank[st]:
                dp[st] += (u - t) * F(s, rank[st])
    return max(dp.values())


def paths():
    for s, m, p in [(2, 2, 1), (3, 2, 1), (2, 3, 1), (2, 3, 2)]:
        pts = vertices(s, m, p)
        assert min(s + sum(c) - path(s, m, c) for c in pts) >= 0
        print("paths", s, m, p, "vertices", len(pts))


def subsets(weights, k):
    return combinations(range(len(weights)), k)


# Individual FDP values have denominator dividing 420.
@lru_cache(None)
def overlap(ws, m):
    g = len(ws)
    labels = np.array(list(product(ACTIVE, repeat=g)), dtype=np.int64)
    w = np.array(ws, dtype=np.int64)
    tests = np.arange(1, 8)
    count = np.sum((labels[:, :, None] <= tests) * w[None, :, None], axis=1)
    best = np.full(len(labels), -7 * 420, dtype=np.int64)
    used = 0
    for sig in combinations_with_replacement(range(1, 9), m):
        passes = np.array([sum(a <= k for a in sig) for k in tests])
        r = np.max((count + passes >= tests) * tests, axis=1)
        T = np.max((w[:, None] + passes >= tests) * tests, axis=1)
        f = np.sum(w * (labels <= r[:, None]), axis=1) * (420 // np.maximum(1, r))
        solo = np.sum((w * (420 // T)) * (labels <= T), axis=1)
        best = np.maximum(best, f - solo)
        used += len(labels)
    for k in range(2, g):
        for sub in subsets(ws, k):
            p, _ = overlap(tuple(ws[i] for i in sub), m)
            best -= p[tuple((labels[:, sub] - 1).T)]
    if g > 2:
        best = best.clip(min=0)
    return best.reshape((7,) * g), used


def excess(bank, ws, m, eps=F(0), inflate=None):
    pair = extra = F(0)
    for k in range(2, len(ws) + 1):
        for sub in combinations(ws, k):
            p, _ = overlap(sub, m)
            if k == 2:
                pair += curve(bank, np.pad(p, ((0, 1), (0, 1))).tolist(), eps)
            else:
                extra += F(int(p.sum()), 420 * 140 ** (k - 1)) * (
                    inflate[k] if inflate else 1
                )
    return pair + extra


def single_signal(ws, fine):
    N, L = (2000, 480) if fine else (1000, 240)
    v = fees(ws[0], 1, N, L)
    for s in ws[1:]:
        v = dual(v, fees(s, 1, N, L))
    return F(int(v[-1]), S)


def double_signal(s, fine, eps=F(0), residual=None):
    # True weights s,1,...,1. Use pass at rank 3 to link the groups.
    other = 5 - s
    N, L, d, q = (600, 480, 48, 64) if fine else (400, 360, 32, 40)
    A = fees(s, 2, N, L)
    B = fees(1, 2, N, L)
    total = (1 + other * eps) * N
    extra = total.numerator // total.denominator - N
    rest = residual(N, other + 1, eps) if residual else range(N + extra, extra - 1, -1)
    weight = F(42, 100) if s == 2 else F(27, 100)
    assert z(3) > 2
    grid = [None] + [F(i * 4, q) - 2 for i in range(q + 1)] + [None]
    assert grid[1] == -2 and grid[-2] == 2
    locations = [z(F(s * i, d)) for i in range(1, d)]
    axis = [(arb(i) / N).sqrt() for i in range(N + 1)]
    best = F(-1)
    for l, r in pairwise(grid):
        tab = B.copy()
        if r is not None:
            val = real(r)
            for j in range(N):
                a = cdf((val - axis[j] * z(3)) / axis[N - j])
                tab[j] = min(tab[j], ceil(a * 2 * S / 3))
            tab[-1] = 0
        tab = np.pad(tab, (0, extra), mode="edge")
        both = tab
        for _ in range(other - 1):
            both = dual(both, tab)
        for i in range(N + 1):
            lower = F(0)
            if l is not None and i + 1 < N:
                angle = axis[i + 1]
                st = axis[N - i - 1]
                y = sum(cdf((real(l) - angle * t) / st) for t in locations)
                lower = F(-ceil(-y * S / d), S)
            here = (weight * int(A[i]) + int(both[rest[i]])) / S - (1 - weight) * F(
                s, s + 2
            ) * lower
            best = max(best, here)
    H = sum(F(s, j) for j in range(s + 1, s + 3))
    print("gate 3", s, "joint upper per signal", float(best))
    return 2 * best + (1 - weight) * H


def triple_signal(fine, eps=F(0), residual=None):
    N, L = (20000, 960) if fine else (14000, 720)
    a = fees(1, 3, N, L).copy()
    # nonpositive.md: a second, independent singleton bound up to x=.9.
    assert N % 100 == 0
    for j in range(81 * N // 100):
        q = (OFFSET + SLOPE * F(j + 1, N)) * S
        a[j] = min(a[j], -((-q.numerator) // q.denominator))
    if not eps:
        B = dual(a, a)[::-1]
    else:
        rest = residual(N, 2, eps)
        assert np.all(a[1:] >= a[:-1])
        bound = max(int(a[i]) + int(a[min(j, i)]) for i, j in enumerate(rest))
        ax = np.pad(a, (0, 2 * N), mode="edge")
        # Only the part up to floor((1+2 eps)*N) is needed.
        lg = residual(N, 3, eps)[0] + 1
        pair = dual(ax[:lg], ax[:lg])
        B = np.array([min(bound, pair[j]) for j in residual(N, 3, eps)], dtype=np.int64)
    A = fees(2, 3, N, L)
    # two-groups.md: price for each of two weak signals, with a free third.
    rows = prices()[(2, 3)]
    assert len(rows) == 1 and rows[0][0] == F(6, 5)
    rate = real(rows[0][1]) / 2
    cap = ceil(real(F(11, 30)) * S)
    E = np.full(N + 1, cap, dtype=np.int64)
    for j in range(N - 1):
        E[j] = min(cap, ceil(rate * (arb(j + 1) / (N - j - 1)).sqrt() * S))
    # Mix the path bound and free-signal bound at the largest x^2 bin.
    vals = np.full(N + 1, 10**13, dtype=np.int64)
    for u in range(101):
        other = 100 * B + u * A + (100 - u) * E
        trial = (
            100 * B
            + u * A
            + (100 - u) * (6 * S // 5)
            + 2 * np.maximum.accumulate(other)
        )
        vals = np.minimum(vals, trial)
    idx = int(np.argmax(vals))
    answer = F(int(vals[idx]), 100 * S)
    print(
        "three signals budget",
        N,
        "panels",
        L,
        "peak index",
        idx,
        "value",
        float(answer),
    )
    return answer


def check(fine):
    ctx.prec = 160 if fine else 100
    paths()
    bank = Bank(fine)
    for ws in PATTERNS:
        n = sum(ws)
        m = 7 - n
        o = excess(bank, ws, m)
        if m == 1:
            p = single_signal(ws, fine)
        elif m == 2:
            p = double_signal(ws[-1], fine)
        else:
            p = triple_signal(fine)
        total = n + o + p
        print(
            "groups",
            ws,
            "overlap",
            float(o),
            "bonus",
            float(p),
            "upper / h times 1e9",
            -((-total * 10**9) // 1),
        )
        assert total < 7
    print("overlap arrays", overlap.cache_info().currsize)
    print("PASS all remaining patterns, 5 percent with nonpositive representatives")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions, optionally --fine.")
    check(bool(sys.argv[1:]))

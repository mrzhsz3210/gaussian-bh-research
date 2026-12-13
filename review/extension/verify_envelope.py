"""Bound the expectation of the maximum of the ordered Gaussian tent functions.
No statistical sampling or floating point solver is used. See the proof notes.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

import numpy as np
from flint import arb, ctx
from low_tools import NORM, ROOT, ball, density, require, z

ctx.prec = 96
UNIT = 10**8
STEP = 10**6


def ceil_unit(x):
    require(x.is_finite(), "finite ball")
    return int((x * UNIT).upper().ceil().unique_fmpz())


@lru_cache(None)
def weights(M):
    # Extend endpoint hats by one more cell. The error in replacing phi by its
    # linear approximation at a knot is bounded using |phi''| <= 1.
    d = arb(1) / M
    w = np.array(
        [
            ceil_unit(d * ((-(j * d) * (j * d) / 2).exp() / NORM + d * d / 12))
            for j in range(-4 * M, 4 * M + 1)
        ],
        dtype=np.int64,
    )
    require(w.min() >= 0 and int(w.sum()) <= 2 * UNIT, "weight sum")
    return w


def knots_max(m, h0, t0, M):
    t = ball(t0)
    h = ball(h0)
    x = z(h)
    N = 8 * M + 1
    w = weights(M)
    pos = (N - 1) + np.arange(N)[None, :] - np.arange(N)[:, None]
    p = [(1 + ((x + arb(j) / (M * t)) / ROOT).erf()) / (2 * h) for j in range(1 - N, N)]
    best = np.zeros(N + 1, dtype=np.int64)
    for j in range(2, m + 2):
        # j increases from left to right. The two linear formulas meet at x=0.
        val = np.array(
            [
                max(0, ceil_unit(u * (j - 1) / j if i <= N - 1 else 1 - u / j))
                for i, u in enumerate(p)
            ],
            dtype=np.int64,
        )
        require(val.max() <= UNIT, "kernel bound")
        pre = np.empty((N, N + 1), dtype=np.int64)
        pre[:, 0] = 0
        np.cumsum(val[pos] * w[None, :], axis=1, out=pre[:, 1:])
        # best[b] = largest sum for knots [0,b), over all consecutive blocks.
        new = (pre + np.maximum.accumulate(best[None, :] - pre, axis=1)).max(axis=0)
        require(new.min() >= 0 and new.max() <= 2 * UNIT**2, "integer DP")
        best = new
    # L1 interpolation errors for both rounding the centers and sampling the maximum.
    lam = density(h) / h
    err = sum((2 - arb(1) / j) * lam for j in range(2, m + 2)) / (4 * t * M * M * NORM)
    tail = (arb(4) / ROOT).erfc()
    return arb(int(best[-1])) / UNIT**2 + err + tail


def table(m, h0, M):
    # t = r/sqrt(1-r^2), r is positive part of the negative correlation.
    # Every t value below is an exact rational.
    ts = [200000]
    while ts[-1] < 7000000:
        ts.append((ts[-1] * 103 + 99) // 100)
    return [(u, ceil_unit(knots_max(m, h0, F(u, STEP), M))) for u in ts]


def discrete_bound(n, m, h0, knots, B, delta=F(0), all_dp=False):
    # Round squared positive correlations DOWN to integer bins, and use the
    # right endpoint of each bin for its reward. The sum of indices is at most floor(B*(1+(n-1)*delta)).
    h = ball(h0)
    c = ceil_unit(sum(density(h) / h - density(j * h) / (j * h) for j in range(2, m + 2)) / NORM)
    cap = F(m, m + 1)

    def up(x):
        return (x.numerator * UNIT + x.denominator - 1) // x.denominator

    def reward(i):
        if i + 1 >= B:
            return up(cap)
        t = 1 + isqrt(((i + 1) * STEP**2) // (B - 1 - i))
        val = min(cap, F(c * t, UNIT * STEP))
        for (l, v), (r, w) in zip(knots, knots[1:]):
            if l <= t <= r:
                chord = F(v * (r - t) + w * (t - l), UNIT * (r - l)) + F(
                    6 * (r - t) * (t - l), 2 * l * l
                )
                val = min(val, chord)
                break
        return up(val)

    g = np.array([reward(i) for i in range(B + 1)], dtype=np.int64)
    require(g.min() >= 0 and g.max() <= UNIT, "bin bounds")
    budget_i = int(B * (1 + (n - 1) * delta))
    dp = np.zeros(budget_i + 1, dtype=np.int64)
    for _ in range(n):
        dp = np.array(
            [
                int((dp[i - min(i, B) : i + 1] + g[min(i, B) :: -1]).max())
                for i in range(budget_i + 1)
            ],
            dtype=np.int64,
        )
    if all_dp:
        return dp
    return F(int(dp[-1]), UNIT)

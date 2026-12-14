"""Finite prices and matched positive-correlation rectangles for two duplicated pairs."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
import numpy as np
import paired6  # locates the earlier interval modules

P, need = paired6.P, paired6.need
raw, XY = paired6.raw, paired6.XY

I, J = np.meshgrid(np.arange(1, 7), np.arange(1, 7))


def indicator(k):
    return (I == k).astype(np.int64) + (J == k)


def costs(M):
    rows = [
        (
            13,
            1,
            0,
            [
                0,
                0,
                0,
                6,
                4,
                20,
                0,
                0,
                0,
                12,
                8,
                14,
                0,
                0,
                0,
                6,
                8,
                30,
                0,
                0,
                0,
                0,
                4,
                40,
                0,
                0,
                0,
                0,
                0,
                20,
            ],
        ),
        (
            10,
            1,
            1,
            [
                0,
                0,
                0,
                6,
                4,
                19,
                0,
                0,
                0,
                12,
                8,
                18,
                0,
                0,
                0,
                6,
                8,
                33,
                0,
                0,
                0,
                0,
                4,
                42,
                0,
                0,
                0,
                0,
                0,
                21,
            ],
        ),
        (
            0,
            3,
            13,
            [
                0,
                0,
                0,
                18,
                12,
                47,
                0,
                0,
                0,
                36,
                24,
                94,
                0,
                0,
                0,
                18,
                24,
                129,
                0,
                0,
                0,
                0,
                12,
                146,
                0,
                0,
                0,
                0,
                0,
                73,
            ],
        ),
    ]
    for m, b, c, vec in rows:
        R = np.zeros((6, 6), dtype=np.int64)
        for i in range(5):
            for k in range(1, 7):
                v = vec[6 * i + k - 1]
                need(v >= 0, "coefficient")
                R[i + 1, :k] += v
                R[i, :k] -= v
        need(np.all(R + R.T >= 2 * (b * (M + m * indicator(2)) + c)), "positive price")
    counter = 0
    for m, d in [(13, 0), (10, 1)]:
        residual = M + m * indicator(4) + d - 30 * (1 - (I <= 3).astype(int) - (J <= 3))
        for r in combinations_with_replacement(range(7), 6):
            need(
                sum(int(residual[i, j:].sum()) for i, j in enumerate(reversed(r))) <= 0,
                "negative price",
            )
            counter += 1
    print(
        "PASS three positive rectangle prices and",
        counter,
        "upper-set tests for nonpositive correlation",
    )


def interpolate(x, y, t, upper):
    need(
        x.min() >= -P and x.max() <= 7 * P and y.min() >= -P and y.max() <= 7 * P,
        "range",
    )
    need(np.all(x[1:] >= x[:-1]) and np.all(y[1:] >= y[:-1]), "curves")
    z = np.searchsorted(x, t, side="right" if upper else "left")
    a = np.maximum(0, z - 1)
    b = np.minimum(len(x) - 1, z)
    den = np.where(a != b, x[b] - x[a], 1)
    need(den.min() > 0, "inversion")
    # two factors at most 8*P, safe for int64
    num = np.clip(t - x[a], 0, den) * (y[b] - y[a])
    return y[a] + ((num + den - 1) // den if upper else num // den)


@lru_cache(6)
def tables(h, N):
    # Match at C(6,6). Increasing in the matched mass, decreasing with h.
    lo, hi = raw(h, False)
    lo = lo[::-1]
    hi = hi[::-1]
    origin = np.zeros(len(XY), dtype=np.int64)
    lo = np.vstack([np.minimum(origin, lo[0]), lo])
    hi = np.vstack([np.minimum(origin if h else np.maximum(hi[0], 0), hi[0]), hi])
    need(0 <= h <= F(1, 600) and P % N == 0, "grid")
    t = np.arange(6 * N + 1) * (P // N)
    lower = np.stack(
        [interpolate(hi[:, -1], lo[:, i], t, False) for i in range(len(XY))], axis=1
    )
    upper = np.stack(
        [interpolate(lo[:, -1], hi[:, i], t, True) for i in range(len(XY))], axis=1
    )
    lower[:, -1] = upper[:, -1] = t
    need(np.all(lower <= upper), "enclosures")
    return lower, upper


def ceilv(z):
    return int(z.upper().ceil().unique_fmpz())


def floorv(z):
    return int(z.lower().floor().unique_fmpz())


def price(w, lo, hi):
    need(8 * P * sum(abs(int(x)) for x in w) < 2**62, "int64 price")
    return np.maximum(w, 0) @ hi.T + np.minimum(w, 0) @ lo.T


def maxcost(grid, p=P, mu=1):
    need(
        abs(p) <= 2 * P
        and mu in (1, 2)
        and int(grid.max()) <= P
        and int(grid.min()) >= 0,
        "direction scale",
    )
    # For a vector of upper G-values at one anchor, the other is reversed.
    X = grid[:, None]
    Y = grid[None, :]
    fee = np.minimum(X, Y) - mu * np.maximum(0, p - X - Y)
    return int(np.max(fee + fee[::-1, ::-1]))

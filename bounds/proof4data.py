"""Integer enclosures and threshold geometry for the four-test mixed comparison."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise

import numpy as np
from curves import PAIRS, P, ball, levels, monotone_grid, need, table_column
from flint import arb

S = 600000
INF = 41
N = 4000
GEO = {
    "A": (2, 48, 0, 48, 0),
    "B": (60, 100, 60, 100, 2),
    "C": (6, 15, 33, 100, 2),
    "D": (15, 30, 18, 100, 2),
    "E": (30, 44, 30, 100, 2),
    "F": (0, 6, 42, 100, 2),
    "X": (0, 6, 42, 100, 3),
    "G": (44, 60, 44, 100, 2),
}


def up(t):
    return -(-t.numerator // t.denominator)


@lru_cache(None)
def true_grid(h):
    return monotone_grid(h, None, N)


@lru_cache(None)
def minus_grid(h):
    if h == 0:
        z = np.zeros((len(levels()) + 1, 10), dtype=np.int64)
        return z, z
    return tuple(
        np.stack(x, axis=1) for x in zip(*(table_column(h, i, j, True) for i, j in PAIRS))
    )


def lower_pos(k):
    return k * (N // 100)


def true_blocks(l, r, a, b):
    # g=C(1,1) in [(100-b)/100,(100-a)/100].
    i, j = lower_pos(100 - b), lower_pos(100 - a)
    lo = true_grid(l)[0][i:j]
    hi = true_grid(r)[1][i + 1 : j + 1]
    need(np.all(hi >= lo), "true endpoint bounds")
    neg = None
    if b == 100:
        neg = (minus_grid(l)[0][:-1], minus_grid(r)[1][1:])
        need(np.all(neg[1] >= neg[0]), "negative endpoint bounds")
    else:
        need(100 - b > 100 * r, "negative branch excluded")
    return (lo, hi), neg


@lru_cache(140)
def alt_grid(h, t, k):
    if t == INF:
        need(k == 4, "uncapped endpoint")
        mat = (np.arange(N + 1, dtype=np.int64) * (P // N))[:, None] * np.arange(1, 5)
        return mat, mat
    return monotone_grid(h, t, N, k)


def alt_blocks(l, r, a, b):
    k = min(4, max(1, int((a + b + 1) // 2)))
    i = min(N - 1, int(N * l * a))
    j = min(N, up(N * b / k))
    need(0 <= i < j <= N and a < b <= INF, "alternative cells")
    p, q = alt_grid(l, a, k)
    s, t = alt_grid(r, b, k)
    # The left side of a matched rectangle decreases and the right side increases.
    bot = np.column_stack((s[i:j, :k], p[i:j, k:]))
    top = np.column_stack((q[i + 1 : j + 1, :k], t[i + 1 : j + 1, k:]))
    need(np.all(top >= bot), "alternative endpoint bounds")
    cap = P if b == INF else min(P, up(P * r * b / (1 - 4 * r)))
    return bot, top, cap, up(min(b, F(12)) * P)


@lru_cache(100)
def phi_tail(t):
    return (2 * ball(t)).erfcinv() * arb(2).sqrt()


@lru_cache(100)
def hz(h):
    if not h:
        return arb(0), arb(1)
    z = phi_tail(h)
    m = ball(h) * (2 * arb.pi()).sqrt() * (z * z / 2).exp()
    return m, z * m


@lru_cache(40)
def log_grid(hi):
    m = hz(hi)[0]
    return [
        2 * x / (1 + (1 + 2 * m * m * x).sqrt())
        for x in [(arb(128) / j).log() for j in range(1, 129)]
    ]


def gains(lo, hi, t):
    # Independent of the penalty mu. Lower bound on the subtracted C(1,t).
    need(1 <= t <= 4, "positive penalty cut")
    small, coef = hz(lo)
    m = hz(hi)[0]
    p0 = 1 / (2 * arb.pi()).sqrt()
    c = 2 * arb(2).log() / (1 + (1 - 2 * m * m * arb(2).log()).sqrt())
    if lo:
        c = c.min((1 / m - 1 / hz(2 * hi)[0]) / small)
    val = ball(t).log()
    u = log_grid(hi)
    # A variable mesh in w. Last interval is [32,infinity).
    edges = [F(0), F(3, 2)]
    for last, step in [
        (F(2), F(1, 512)),
        (F(3), F(1, 128)),
        (F(5), F(1, 32)),
        (F(8), F(1, 8)),
        (F(16), F(1, 2)),
        (F(32), F(1)),
    ]:
        while edges[-1] < last:
            edges.append(edges[-1] + step)
    root = arb(2).sqrt()
    cap = arb(161) / 1000
    for a, b in pairwise(edges):
        w = ball(b)
        rootw = (1 + (small * w) ** 2).sqrt()
        offset = val * rootw / w - coef * w / (1 + rootw)
        # If x is in a right-endpoint subinterval of (0,1], plug in its right endpoint.
        hit = sum((-(z / w + offset) / root).erfc() for z in u) / 256
        cost = cap if a == 0 else cap.min(p0 * c / ball(a))
        yield cost, hit
    yield p0 * c / 32, arb(0)


@lru_cache(1200)
def gain_table(lo, hi, t):
    return list(gains(lo, hi, t))


@lru_cache(None)
def penalty(lo, hi, t, mu):
    if not mu:
        return P * 161 // 1000
    mx = arb(0)
    for f, g in gain_table(lo, hi, t):
        mx = mx.max(f - ball(mu) * g)
    return int((mx * P).upper().ceil().unique_fmpz()) + 1

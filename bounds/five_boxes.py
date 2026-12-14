"""Bivariate enclosures for the fixed level q=1/20 and K=5.

The same angular parameter applies to every column of a price. A linear
combination of the chords reaches its maximum at an endpoint of a panel.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np
from curves import P, ball, levels, need, quant, table_column
from flint import arb

H = F(1, 100)
N = 5
XY = list(combinations_with_replacement(range(1, N + 1), 2))
HEIGHT = 5 * P


def stack(entries):
    return tuple(np.stack(vals, axis=1) for vals in zip(*entries))


@lru_cache(2)
def full_tables(neg):
    return stack([table_column(H, i, j, neg, limit=5) for i, j in XY])


@lru_cache(80)
def true_table(a, b, neg):
    need(0 <= a < b <= 100, "edge range")
    lo, hi = full_tables(neg)
    A = (100 - b) * (P // 100)
    B = (100 - a) * (P // 100)
    use = (lo[:-1, 0] <= B) & (hi[1:, 0] >= A)
    # Both ends of each possibly relevant angular interval.
    mask = np.r_[use, False] | np.r_[False, use]
    if not np.any(mask):
        return None
    return lo[mask], hi[mask]


@lru_cache(96)
def positive(t):
    need(0 <= t <= 100, "bit threshold")
    if t == 0 or t == 100:
        factor = P if t == 100 else 0
        v = np.tile(factor * np.arange(1, 6, dtype=np.int64), (len(levels()) + 1, 1))
        return v, v
    return stack([table_column(H, i, t, limit=5) for i in range(1, 6)])


def bit_table(t, neg):
    if not neg:
        return positive(t)
    lo, hi = positive(100 - t)
    m = P * np.arange(1, 6, dtype=np.int64)
    return m - hi, m - lo


def inner(weights, box):
    lo, hi = box
    need(np.all(hi >= lo) and lo.min() >= -P and hi.max() <= 6 * P, "knot enclosures")
    need(sum(abs(int(w)) for w in weights) * 6 * P < 2**63, "integer product")
    return int((hi @ np.maximum(0, weights) + lo @ np.minimum(0, weights)).max())


def true_bound(terms, left, right):
    caps = []
    for neg in (False, True):
        table = true_table(left, right, neg)
        if table is None:
            continue
        w = terms[int(neg)]
        sym = np.array(
            [w[i - 1, j - 1] + (w[j - 1, i - 1] if i != j else 0) for i, j in XY],
            dtype=np.int64,
        )
        caps.append(inner(sym, table))
    need(bool(caps), "nonempty edge range")
    return max(caps)


def ceil(v):
    return -(-v.numerator // v.denominator)


@lru_cache(None)
def curve_error(a, b):
    # Upper bounds for 10^8 times the interpolation error in the cut.
    # This function concerns the positive branch. Reflect t for the negative one.
    need(0 <= a < b <= 100, "interpolation interval")
    d = b - a
    simple = ceil(P * d / 4)
    if a == 0 or b == 100:
        return (simple,) * 5
    x = quant(H, a)
    y = quant(H, b)
    Z = abs(x).max(abs(y))
    p0 = 1 / (2 * arb.pi()).sqrt()
    factor = ball(H) * (Z * Z / 2).exp() / p0
    val = []
    for i in range(1, 6):
        if a <= i <= b:
            val.append(simple)
            continue
        zi = quant(H, i)
        distance = zi - x if i < a else y - zi
        need(distance > 0, "quantile separation")
        c1 = 2 * p0 * (-arb(1) / 2).exp() / distance
        c2 = p0 * (2 * Z / distance).sqrt()
        cost = P * factor * c1.max(c2) * ball(d) ** 2 / 8
        val.append(min(simple, int(cost.upper().ceil().unique_fmpz()) + 1))
    return tuple(val)


@lru_cache(None)
def mesh(a, b, tol):
    need(not a < 20 < b, "surcharge kink")
    e = (curve_error(a, b), curve_error(100 - b, 100 - a))
    if max(max(z) for z in e) <= tol:
        return [(a, b, e)]
    mid = (a + b) / 2
    need(mid.denominator <= 2**40, "mesh depth")
    return mesh(a, mid, tol) + mesh(mid, b, tol)


def node_bound(terms, v, t):
    fee = ceil(P * min(t, 20)) * v
    return [inner(terms[int(neg)].ravel(), bit_table(t, neg)) + fee for neg in (False, True)]

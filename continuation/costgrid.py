"""Outward integer tabulation of the height bound for repeated groups.

Only FLINT enclosures and signed integer arrays. The bin price at j uses
the right endpoint of [j/N,(j+1)/N]. Index N is an extra endpoint.
"""

from fractions import Fraction as F
from functools import lru_cache

import numpy as np
from flint import arb

from global_bound import quantile, real
from seven_upper import ceil

S = 10**9
UNIT = 2**20
STEP = 2**13


@lru_cache(None)
def z(v):
    return quantile(v / 140 if isinstance(v, F) else F(v, 140))


@lru_cache(None)
def error_table():
    return np.array(
        [ceil((arb(i) / STEP).erf() * S) for i in range(5 * STEP)] + [S], dtype=np.int64
    )


@lru_cache(None)
def multipliers(n):
    den = 2 * arb(2).sqrt()
    return np.array(
        [ceil((arb(i) / (n - i)).sqrt() / den * UNIT) for i in range(1, n)],
        dtype=np.int64,
    )


@lru_cache(None)
def fees(s, m, n, L):
    return tabulate(s, m, L, multipliers(n), 2)


def tabulate(s, m, L, scales, endpoints):
    n = len(scales) + 1
    top = F(s * m, s + m)
    assert (top * L).denominator == 1
    widths = []
    for j in range(1, int(top * L)):
        v = F(j, L)
        w = sum(
            (
                z(v * r / (r - s)) - z(r * (1 - v / s))
                for r in range(s + 1, s + m + 1)
                if v < F(s * (r - s), r)
            ),
            arb(0),
        )
        assert w > 0
        widths.append(ceil(w * UNIT))
    assert int(max(scales)) * int(max(widths)) < 2**60
    assert UNIT**2 % STEP == 0 and 2 * L * S < 2**60
    factor = UNIT**2 // STEP
    lookup = error_table()
    out = []
    for j in range(0, n - 1, 256):
        p = scales[j : j + 256, None] * np.array(widths, dtype=np.int64)[None, :]
        idx = np.minimum(5 * STEP, (p + factor - 1) // factor)
        out.extend(((S + lookup[idx].sum(axis=1) + L - 1) // L).tolist())
    out.extend([ceil(real(top) * S)] * endpoints)
    assert len(out) == n - 1 + endpoints and min(out) > 0 and max(out) <= 2 * S
    return np.array(out, dtype=np.int64)


def dual(a, b):
    assert len(a) == len(b) and 0 <= np.min(a) and 0 <= np.min(b)
    assert int(max(a)) + int(max(b)) < 10 * S
    return np.array(
        [np.max(a[: i + 1] + b[i::-1]) for i in range(len(a))], dtype=np.int64
    )

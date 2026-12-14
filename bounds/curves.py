"""Interval enclosures of bivariate lower rectangles. Fractions in, integer bounds out."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement

import numpy as np
from flint import arb

P = 10**8
J = 1024
SMALL_PARTS = 16
ORDER = 4
PAIRS = list(combinations_with_replacement(range(1, 5), 2))


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def ball(a):
    return arb(a.numerator) / a.denominator


@lru_cache(None)
def knots():
    # Dyadic unit intervals. No zero in a quadrature panel.
    n = SMALL_PARTS
    need(J % 32 == 0 and n >= 16 and ORDER >= 4, "quadrature parameters")
    x = [F(n + i, n * 2**k) for k in range(30, 10, -1) for i in range(n)]
    x.extend(F(i * i, J * J) for i in range(J // 32, J + 1))
    need(x[0] == F(1, 2**30) and x[-1] == 1, "mesh endpoints")
    return tuple(x)


@lru_cache(None)
def levels():
    x = knots()
    data = []
    gl = [arb.legendre_p_root(ORDER, i, weight=True) for i in range(ORDER)]
    for a, b in zip(x, x[1:]):
        need(0 < b - a <= a / 15 and (b - a) ** 2 / (4 * a) <= F(11, 10 * J * J), "mesh ratios")
        mid = ball((b + a) / 2)
        rad = ball((b - a) / 2)
        data.append([((mid + rad * z) ** 2, rad * weight) for z, weight in gl])
    return data


@lru_cache(8)
def angles(h):
    pi = arb.pi()
    u = 1 / (2 * pi).sqrt()
    if h:
        z = (2 * ball(h)).erfcinv() * arb(2).sqrt()
        m = ball(h) * (z * z / 2).exp() / u
        W = 2 / m
    else:
        W = arb(16)
    # w=Wx, x from 0 to 1, and m^2 W^2/4=1 unless h=0.
    cells = [[(x2, 1 / x2, wt / (1 + x2) if h else wt) for x2, wt in row] for row in levels()]
    return u, W, cells


@lru_cache(256)
def quant(h, i):
    return (2 * ball(h * i)).erfcinv() * arb(2).sqrt()


def table_column(h, i, j, neg=False, limit=4):
    ph, W, cells = angles(h)
    if h:
        zi, zj = quant(h, i), quant(h, j)
        if neg:
            zj = -zj
        A = arb(0) if (i == j if neg else h * (i + j) == 1) else (zi + zj) ** 2 / 8
        B = arb(0) if (h * (i + j) == 1 if neg else i == j) else (zi - zj) ** 2 / 8
        # W*phi(0)*sqrt(a_i*a_j)
        amp = (-(zi * zi + zj * zj) / 4).exp() / (arb.pi() * ball(h))
    else:
        need(not neg, "negative limit")
        A = W * W / 8
        B = arb(0) if i == j else ball(F(i) / j).log() ** 2 / (2 * W * W)
        amp = W * ph * ball(i * j).sqrt()
    need(A >= 0 and B >= 0 and amp > 0, "parameter domain")
    # Cauchy on a radius equal to half the centre for the unscaled kernel.
    miss = F(1, 2**30) + F(2, 15**8) * F(15, 14) + F(11, 10 * J * J)
    pad = int((amp * P * ball(miss)).upper().ceil().unique_fmpz()) + 2
    cum = arb(0)
    vals = [0]
    for row in cells:
        part = arb(0)
        for x2, inv, weight in row:
            part += weight * (-A * x2 - B * inv).exp()
        cum += part
        value = amp * cum
        need(value.is_finite() and value.rad() * P < arb(1) / 4, "precision")
        val = int((value * P).mid().floor().unique_fmpz())
        vals.append(val)
    v = np.array(vals, dtype=np.int64)
    need(np.min(np.diff(v)) >= 0 and v[-1] <= limit * P + pad, "monotone integral")
    if neg:
        return v - pad, v + pad
    top = min(i, j) * P
    lo = top.numerator // top.denominator
    hi = -(-top.numerator // top.denominator)
    return lo - v[::-1] - pad, hi - v[::-1] + pad


def interp(axis, arr, grid, up):
    # Flat segments require the lower inverse on the left, upper on the right.
    need(np.all(axis[1:] >= axis[:-1]) and np.all(arr[1:] >= arr[:-1]), "shape")
    need(min(axis.min(), arr.min()) >= -P and max(axis.max(), arr.max()) <= 6 * P, "int64")
    j = np.searchsorted(axis, grid, side="right" if up else "left")
    j0 = np.maximum(0, j - 1)
    j1 = np.minimum(len(axis) - 1, j)
    d = np.where(j0 == j1, 1, axis[j1] - axis[j0])
    need(np.min(d) > 0, "inverse denominator")
    a = arr[j0]
    v = np.clip(grid - axis[j0], 0, d)
    prod = (arr[j1] - a) * v
    return a + ((prod + d - 1) // d if up else prod // d)


def monotone_grid(h, t=None, N=2000, r=4, size=4):
    # t=None uses symmetric entries, matched by C(1,1).
    # Otherwise match the decision cut at C(r,t).
    need(0 <= h <= F(1, 40) and P % N == 0, "grid")
    alt = t is not None
    need(size in (4, 5) and 1 <= r <= size, "cut dimension")
    x = np.arange(1, size + 1, dtype=np.int64)
    g = np.arange(N + 1, dtype=np.int64) * (P // N) * (r if alt else 1)
    if alt:
        need(0 <= t <= (40 if size == 4 else 100), "alternative cut")
        if t == 0:
            z = np.minimum(g[:, None], x * P)
            return z, z
        if h * t >= 1:
            return g[:, None] * x // r, (g[:, None] * x + r - 1) // r
    entries = (
        list(combinations_with_replacement(range(1, size + 1), 2))
        if not alt
        else [(i, t) for i in range(1, size + 1)]
    )
    ref = r - 1 if alt else 0
    rows = [table_column(h, i, j, limit=size) for i, j in entries]
    # First positive knot is at independence (or w=16 if h=0).
    # Prepend the extended curve. At h=0 the true tail is covered by
    # the whole box between zero and the first upper limits.
    lo, hi = [np.stack(a, axis=1) for a in zip(*rows)]
    first = np.zeros(len(entries), dtype=np.int64)
    origin = first if h else np.maximum(hi[0], 0)
    lo = np.vstack((np.minimum(first, lo[0]), lo))
    hi = np.vstack((np.minimum(origin, hi[0]), hi))
    if alt and t < r:
        # Extension after saturation, with knots at each integer.
        for a in range(1, r + 1):
            if a > t:
                point = np.minimum(a, x) * P
                lo = np.vstack((lo, np.maximum(lo[-1], point)))
                hi = np.vstack((hi, np.maximum(hi[-1], point)))
    out_lo = np.column_stack(
        [interp(hi[:, ref], lo[:, j], g, False) for j in range(len(entries))]
    )
    out_hi = np.column_stack(
        [interp(lo[:, ref], hi[:, j], g, True) for j in range(len(entries))]
    )
    out_lo[:, ref] = g
    out_hi[:, ref] = g
    out_lo = np.maximum(out_lo, 0)
    out_hi = np.minimum(out_hi, size * P)
    need(np.all(out_lo <= out_hi), "inverse order")
    return out_lo, out_hi

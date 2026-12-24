"""Single-rank payments, with a band of possible intervening observations."""

import itertools
from fractions import Fraction as F

import numpy as np
from flint import arb
from global_bound import ceil, density, quantile, real, tail

P = F(1, 20)
D = F(1, 100)
LO = 61
HI = 86
START = F(3, 4)
WIDTH = F(1, 2)
S = 10**8
R = tuple(F(i, 40) for i in range(22)) + (
    F(11, 20),
    F(3, 5),
    F(13, 20),
    F(7, 10),
    F(3, 4),
    F(4, 5),
    F(9, 10),
)


def shape(g, t, y):
    return (
        density(t)
        * g
        / (1 + 2 * g).sqrt()
        * (-g * t * (t + y) - g * g * y * y / (2 * (1 + 2 * g))).exp()
    )


def peak(t, y):
    def d(g):
        return (
            1 / g
            - 1 / (1 + 2 * g)
            - t * (t + y)
            - g * (1 + g) * y * y / (1 + 2 * g) ** 2
        )

    a, b = arb(0), arb(1)
    for k in range(38):
        x = (a + b) / 2
        if d(x) > 0:
            a = x
        else:
            assert d(x) < 0
            b = x
    assert a > 0 and b < 1
    return a, b


def upper_corrections(t, fine):
    n = 160 if fine else 90
    offset = real(F(2, n))

    def ratio(x):
        return density(x) * real(P) / (tail(x) * density(t))

    z = [(v * v - t * t, ratio(v + offset)) for v in [t + offset * i for i in range(n)]]
    m = 30 if fine else 15
    A = []
    for j, r in enumerate(R):
        row = []
        if r < F(7, 40):
            for i in range(m):
                a = real(r + F(i, 40 * m))
                b = real(r + F(i + 1, 40 * m))
                g = a / (1 - a)
                h = b / (1 - b)
                price = max(ceil(c * (-v * g).exp(), S) for v, c in z)
                row.append((g, h, arb(price) / S))
        A.append(row)
    return A


def envelope(t, y, A):
    lo, hi = peak(t, y)
    out = []
    for j, r in enumerate(R):
        a = real(r / (1 - r))
        g = a.max(lo)
        v = shape(g, t, y) * hi.max(a) / g
        if A[j] and y < real(START):
            b = real(R[j + 1] / (1 - R[j + 1]))
            if b < lo:
                v = shape(b, t, y)
        elif A[j] and y >= real(START):
            w = max(
                ceil(
                    shape(h, t, y)
                    * ratio
                    * ((h - g) * (t * (t + y) + y * y / 4)).exp(),
                    S * 100,
                )
                for g, h, ratio in A[j]
            )
            v = v.min(arb(w) / (S * 100))
        out.append(v)
    return out


def excess(t):
    return density(t) - t * tail(t)


def intercept(t, fine):
    m = 240 if fine else 160
    v = 1000 if fine else 640
    n = 36 if fine else 24
    p = real(P)
    assert tail(t + 2) < 2 * p / HI
    z = [t + arb(2 * j) / v for j in range(v + 1)]
    cuts = [tail(x) / p for x in z]
    coeff = np.array(
        [-ceil(-(LO * q - 2).max(0) / (LO - 2), S) for q in cuts[1:]], np.int64
    )
    ylist = [real(START) * i / n for i in range(n + 1)]
    assert LO * tail(t + ylist[-1]) > p
    mass = [
        v - y + (excess(t + v) - excess(t + y)) / p
        for y, v in itertools.pairwise(ylist)
    ]
    rel = []
    for i, y in enumerate(ylist[:-1]):

        def rate(x, q, y=y, i=i):
            if not i:
                return (density(x) / density(t)) ** 2 / q
            return (
                density(x)
                / density(t)
                * (1 - tail(x + y) / (q * p))
                / (1 - tail(t + y) / p)
            )

        rel.append([ceil(rate(x, q), S) for x, q in zip(z, cuts)][:-1])
    rel = np.array(rel, dtype=np.int64)
    assert rel.min() > 0 and rel.max() < 2 * S
    out = [0] * len(R)
    step = F(1, 2 * m)
    edges = sorted(set([step * i for i in range(m)] + list(R) + [F(1, 2), F(1)]))
    for a, b in itertools.pairwise(edges):
        g = real(a / (1 - a))
        exp = np.array(
            [ceil((-g * (x * x - t * t)).exp(), S) for x in z[:-1]], np.int64
        )
        cap = (-((-exp * rel) // S) - coeff).max(axis=1)
        assert cap.min() > 0 and cap.max() <= S
        if a >= F(1, 2):
            beta = g / (1 + 2 * g).sqrt()
        else:
            beta = real(b) / (1 - real(b) ** 2).sqrt()
        c = density(t) * beta / real(D)
        h = sum(
            int(w) * M * (-g * t * (t + y) - g * g * y * y / (2 * (1 + 2 * g))).exp()
            for w, M, y in zip(cap, mass, ylist)
        )
        cost = ceil(c * h, 1)
        for j, r in enumerate(R):
            if a >= r and (j == len(R) - 1 or a < R[j + 1]):
                out[j] = max(out[j], cost)
    return np.array(out, dtype=np.int64)


def curve(fine):
    n = 128 if fine else 80
    t = quantile(P)
    p = real(P)
    assert t > real(F(16448, 10000)) and t * t > arb(41) / 16
    assert quantile(P / HI) < t + arb(5) / 2
    assert quantile(P / HI) < real(F(67, 20))
    # When q is at most half the level, suppress the last payment uniformly.
    s = quantile(P / 2)
    loss = 2 * (density(s) / density(t)) ** 2
    assert loss < real(F(13, 20))
    common = intercept(t, fine)
    corr = upper_corrections(t, fine)

    price = []
    low = int(n * START)
    assert F(low, n) == START
    for i in range(4 * n):
        y, u = arb(i) / n, arb(i + 1) / n
        if i < low:
            factor = u - y + (excess(t + u) - excess(t + y)) / p
        else:
            A = tail(t + real(WIDTH) * y) / p
            V = tail(t + y) / p
            den = 1 - A.max(arb(1) / HI)
            factor = (((V * HI).min(arb(1)) - V) / den) * (HI - 2) / HI / n
        assert factor > 0
        price.append([ceil(w * factor / real(D), S) for w in envelope(t, y, corr)])

    assert HI * tail(t + 4 * real(WIDTH)) < p
    rem = (HI - 2) * excess(t + 4) / p
    price.append([ceil(w * rem / real(D), S) for w in envelope(t, arb(4), corr)])
    weights = np.array(price, np.int64).T
    assert np.all(np.diff(weights[7:], axis=0) <= 0)
    base = common + (weights[:, low:].sum(axis=1) + LO - 3) // (LO - 2)
    assert np.all(np.diff(base[7:]) <= 0)
    return n, low, base, weights

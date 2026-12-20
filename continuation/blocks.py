"""Rational lower bounds for block witnesses. No dependencies.

One signal per block. The one-sided signal is clipped from above by
the null transform of the same latent coordinate. See blocks.md.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise, product
from math import comb


def simple(k, r, n, q, clip=True):
    # Bound valid on (0,q]. There is a single filler block when d>0.
    d = k - r * (n + 1)
    assert n >= 2 and r >= 2 and d >= 0 and 0 < q < F(1, 2)
    h = q / k
    p = (1 - (k - 1) * h) * (1 - (n + r - 1) * h) ** (r - 2 + int(d > 0))
    return F(d, k) + F(r * n, k) * (1 + F(r, n + r) * p - ((r - 1) * h if clip else 0))


def best_simple(k, q, clip=True):
    return max(
        (simple(k, r, n, q, clip), r, n)
        for n in range(2, k // 2)
        for r in range(2, 1 + k // (n + 1))
    )


def fixed(k, r, n, q, clip=True):
    """Exact ratio including overlaps. Independent of any search routine."""
    h = q / k
    c, d = r - 1, k - r * (n + 1)
    assert r >= 2 and n >= 2 and d >= 0 and 0 < q < F(1, 2)
    gain = []
    for on in range(2):
        expected = F()
        mass = F()
        for m in range(c + 1):
            start = n + c + on + m * (n - 1)
            for j in range(c - m + 1):
                for f in range(1 + int(d > 0)):
                    rank = start + n * j + d * f
                    remaining = c - m - j + int(d > 0) - f
                    full = start + n * (c - m) + d
                    assert 1 <= rank <= full <= k
                    tail = (
                        (1 - rank * h) ** (remaining - 1) * (1 - full * h)
                        if remaining
                        else 1
                    )
                    prob = (
                        comb(c, m)
                        * comb(c - m, j)
                        * (n * h) ** m
                        * ((rank - n) * h) ** j
                        * (rank * h) ** f
                        * tail
                    )
                    assert prob >= 0
                    mass += prob
                    expected += prob * (1 if on + m + j + f == 0 else F(n, rank))
        assert mass == 1
        if clip and not on:
            left = c - 1 + int(d > 0)
            exclude = (
                (1 - h * (n + c)) ** (left - 1) * (1 - h * (k - 1 - n)) if left else 1
            )
            expected -= c * h * exclude
        gain.append(expected)
    return (r * n * (1 + gain[0] - gain[1]) + d) / k


def differences(values):
    while values:
        yield values[0]
        values = [b - a for a, b in pairwise(values)]


@lru_cache(None)
def bernstein(k, r, n, q, clip=True):
    """Ratio polynomial on [0,q] in the Bernstein basis, degree at most N."""
    N = r - 1 + int(k > r * (n + 1))
    val = [
        fixed(k, r, n, q * i / N, clip)
        if i
        else F(r * n, k) * (1 + F(r, n + r)) + F(k - r * (n + 1), k)
        for i in range(N + 1)
    ]
    # Newton series in t with nodes i/N, then convert to Bernstein.
    power = [F(0)] * (N + 1)
    basis = [F(1)]
    for j, step in enumerate(differences(val)):
        for i, b in enumerate(basis):
            power[i] += b * step
        basis = [
            (N * a - j * b) / (j + 1) for a, b in zip([F(0)] + basis, basis + [F(0)])
        ]
    coeff = [
        sum(power[j] * F(comb(i, j), comb(N, j)) for j in range(i + 1))
        for i in range(N + 1)
    ]
    for u in (F(1, 3), F(3, 7), F(5, 9), F(1)):
        y = sum(comb(N, i) * u**i * (1 - u) ** (N - i) * v for i, v in enumerate(coeff))
        assert y == fixed(k, r, n, q * u, clip)
    return tuple(coeff)


def direct(k, r, n, q, clip):
    """For small test cases sort the actual p-value labels on all cells."""
    h = q / k
    d = k - r * (n + 1)
    signals = [(i, k + 1 if i <= n else n + r, h) for i in range(1, k + 1)]
    high = n + r - 1 if clip else 0
    signals += [(k + 1, i, h) for i in range(1, high + 1)]
    signals.append((k + 1, n + r, 1 - (k + high) * h))
    filler = [(i, h) for i in range(1, k + 1)] + [(k + 1, 1 - q)] if d else [(k + 1, 1)]
    ratio, mass, count = F(0), F(0), 0
    for groups in product(signals, repeat=r):
        w = F(1)
        for _, _, p in groups:
            w *= p
        for i, prob in filler:
            nulls = [b for b, a, p in groups for _ in range(n)] + [i] * d
            labels = sorted(nulls + [a for b, a, p in groups])
            rank = max([0] + [j for j, v in enumerate(labels, 1) if v <= j])
            ratio += w * prob * F(sum(v <= rank for v in nulls), max(1, rank))
            mass += w * prob
            count += 1
    assert mass == 1 and ratio / q == fixed(k, r, n, q, clip)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    cases = [(8, 2, 3), (9, 3, 2), (11, 2, 4), (12, 3, 3), (13, 3, 3), (14, 3, 3)]
    count = sum(
        direct(k, r, n, F(1, 20), clip) for k, r, n in cases for clip in (True, False)
    )
    print("PASS direct sorting", count, "cells including fillers and clipping")
    for k in range(8, 32):
        q = F(1, 20)
        low, r, n = best_simple(k, q)
        a = bernstein(k, r, n, q)
        assert min(a) == a[-1] and a[-1] >= low
        if k == 8:
            assert a[-1] == F(21, 20) - q * F(2643, 8960)
        print(
            k,
            r,
            n,
            k - r * (n + 1),
            "simple and exact floor 1e-9",
            int(low * 10**9),
            int(min(a) * 10**9),
        )
    print("PASS mixed lower bounds")

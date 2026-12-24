"""Finite lower bounds via nonpositive Gaussian representatives.

Checks use one-dimensional monotone Darboux sums and outward rounding.
The last column is a certified lower bound, never a computed maximizer.
"""

import sys
from fractions import Fraction
from functools import lru_cache
from math import comb

from flint import arb, ctx

UNIT = 10**12


def floor(x):
    v = int((x * UNIT).lower().floor().unique_fmpz())
    assert x > arb(v) / UNIT
    return v


def Q(x):
    return (x / arb(2).sqrt()).erfc() / 2


@lru_cache(None)
def z(x):
    assert 0 < x < Fraction(1, 2)
    t = arb(x.numerator) / x.denominator
    r = arb(2).sqrt() * (2 * t).erfcinv()
    assert r > 0 and Q(r).overlaps(t)
    return r


def scalar(x):
    return arb(x.numerator) / x.denominator


def pair(q, a, b, r, panels):
    assert a >= b > 0 and 0 < r < 1
    A = z(q * (a + b))
    sig = (1 - r * r).sqrt()

    def value(t):
        if t == 0:
            return arb(0)
        return Q((A + r * z(q * t)) / sig)

    lo = sum(
        value(a + b * j / panels) - value(b * (j + 1) / panels) for j in range(panels)
    )
    hi = lo + value(a + b) - value(a) + value(b)
    assert 0 < lo < hi
    return [v * scalar(q * b / panels) for v in (lo, hi)]


def star(q, n, panels):
    assert n > 2
    r = 1 / arb(n).sqrt() if q < Fraction(1, 20) else arb(1) / 6
    assert q < Fraction(1, 20) or n <= 36
    sig = (1 - r * r).sqrt()
    A = z(q / 2)
    D = (
        sum(
            Q((A + r * z(q / 2 + q * j / (4 * n * panels))) / sig)
            for j in range(panels)
        )
        / panels
    )
    right = (
        sum(
            Q((A + r * z(q * j / ((n + 1) * panels))) / sig)
            for j in range(1, panels + 1)
        )
        / panels
    )
    assert 0 < right < D
    # K>=2n with integer block sizes
    return (
        (1 - (n - 1) * scalar(q))
        * scalar(q)
        * (arb(1) / 2 - 1 / arb(4 * n))
        * (D - right)
    )


def main(fine):
    ctx.prec = 224 if fine else 160
    z.cache_clear()
    panels = 2048 if fine else 512
    print("Arb precision, panels", ctx.prec, panels)
    q = Fraction(1, 20)
    minus = Fraction(131127, 10**6)
    r = scalar(minus)
    assert 6 * minus < 1
    lo, hi = pair(q, Fraction(1, 7), Fraction(1, 7), r, panels)
    sigma = (1 - r * r).sqrt()
    beta = r / (1 - r)
    s = 2 * q / 7
    cutoff = z(s) * (1 + r) / sigma

    def extra(t):
        y = (z(q * (2 + t) / 7) + r * z(s)) / sigma
        return Q((y + beta * cutoff) / (1 - beta * beta).sqrt())

    # Union over all sets of additional representatives.
    keep = 1 - sum(comb(5, t) * extra(t) ** t for t in range(1, 6))
    assert 1 > keep > 1 - 5 * scalar(q)
    p = scalar(q) + comb(7, 2) * keep * lo
    assert arb(1839660) / (140 * 262144) < p
    print("seven, pair lower, negative upper, certified probability lower, units 1e-12")
    print(floor(lo), floor(-hi), floor(p))
    print("Retained fraction lower, units 1e-12", floor(keep))
    print("denominator, N, excess/q^2, 4eT*excess/q^2, units 1e-12")
    for d in (20, 1000, 10**6, 10**12, 10**30):
        q = Fraction(1, d)
        T = z(q) ** 2
        n = int((T * T).floor().unique_fmpz())
        assert n > 2 and n - 1 < d
        gain = star(q, n, panels) * d * d
        assert gain > 0
        print(d, n, floor(gain), floor(4 * arb(1).exp() * T * gain))
    print("PASS finite lower bounds on nonpositive blocks")


if __name__ == "__main__":
    main("--fine" in sys.argv)

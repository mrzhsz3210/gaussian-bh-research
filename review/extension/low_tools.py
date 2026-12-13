"""Basic routines and the multiple-null cost for the small-q certificate.
The numerical operations with transcendental functions use only Arb balls.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as cwr
from math import factorial, prod

from flint import arb, ctx

ctx.prec = 96
ROOT = arb(2).sqrt()
NORM = (2 * arb.pi()).sqrt()


def require(test, where):
    if not test:
        raise ArithmeticError(where)


def ball(x):
    return arb(x.numerator) / x.denominator


def z(u):
    return (2 * u - 1).erfinv() * ROOT


def density(u):
    x = z(u)
    return (-x * x / 2).exp() / NORM


@lru_cache(None)
def extra(s, m):
    value = F()
    for bins in cwr(range(1, s + m + 1), s):
        H = max([F(0)] + [F(j, max(j, b)) for j, b in enumerate(bins, 1) if b <= j + m])
        v = H - bins.count(1)
        if v > 0:
            ways = factorial(s) // prod(factorial(t) for t in Counter(bins).values())
            value += v * ways
    return value

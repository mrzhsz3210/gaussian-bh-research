"""Finite checks for the transition in scale.md. No fitted constants.

The binary64 search only chooses a rational point of evaluation. The
bounds use outward rounded Arb arithmetic. No LP or external data.
"""

import math
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product

from flint import arb, ctx

LOW = F(2741983787540, 10**13)
HIGH = F(2741983787541, 10**13)
TARGET = 1160
CUTOFF = 16384


def rat(x):
    return arb(x.numerator) / x.denominator


@lru_cache(None)
def weight(n, m=1):
    n, m = arb(n), arb(m)
    return (n + m) * (n * (1 + m / n).log() + m * (1 + n / m).log()) / (n * m)


def gain(x):
    return x * (1 - x).exp()


def slope(x):
    return (1 - x) * (1 - x).exp()


def price(t):
    return weight(1) * slope(t)


def base(t):
    return weight(1) * gain(t) * (1 + t) / 2


def envelope(C, r, b, bits):
    # Maximum on [0,1] of C*g(x) - r*x - b*x^2/2.
    # A maximizer there exists for C>0, b>=0 and 0<=r<=C*e.
    assert C > 0 and 0 <= r < C * arb(1).exp() and b >= 0
    left, right = 0, 1 << bits
    cr, cb = float(r / C), float(b / C)
    while right - left > 1:
        m = (left + right) // 2
        u = m / (1 << bits)
        if (1 - u) * math.exp(1 - u) > cr + cb * u:
            left = m
        else:
            right = m
    x = arb(left) / (1 << bits)
    assert 0 <= x <= 1
    v = C * gain(x) - r * x - b * x * x / 2
    derivative = C * slope(x) - r - b * x
    # On the closed interval, second derivative is at most -(C+b).
    return v, v + derivative**2 / (2 * (C + b))


def mixed_entry(t, n, bits):
    v, u = envelope(weight(n), arb(0), price(t) / (n * t), bits)
    loss = arb(n).log() + base(t)
    return v - loss, u - loss


def upper_integer(x, scale):
    # Check the printed ceiling as a strict upper bound.
    cut = int((x * scale).upper().ceil().unique_fmpz())
    assert x < arb(cut) / scale
    return cut


def transition(fine):
    ctx.prec = 192 if fine else 128
    bits = 49 if fine else 39
    grid = 200 if fine else 100
    lo, hi = rat(LOW), rat(HIGH)
    tmin = arb(27) / 100
    assert tmin < lo < hi < 1
    assert 14 * tmin**2 > 1
    assert base(tmin) < 1 < base(lo)
    n = arb(CUTOFF)
    tail = 1 + (n.log() + 2 + 1 / n) / n - base(lo)
    assert tail < 0
    below, _ = mixed_entry(lo, TARGET, bits)
    _, above = mixed_entry(hi, TARGET, bits)
    assert below > 0 > above
    print("Arb precision, search bits, grid", ctx.prec, bits, grid)
    print("D_1160 root between", LOW, "and", HIGH)
    print(
        "1e16 ceilings on -D(left), D(right)",
        upper_integer(-below, 10**16),
        upper_integer(above, 10**16),
    )
    print("n >= 16384, ceiling in 1e-10", upper_integer(tail, 10**10))
    worst = arb(-10)
    tested = 0
    for n in range(14, CUTOFF):
        if n == TARGET:
            continue
        _, bound = mixed_entry(lo, n, bits)
        assert bound < 0, (n, bound)
        worst = worst.max(bound)
        tested += 1
    print(
        "other integers >=14 checked",
        tested,
        "ceiling in 1e-14",
        upper_integer(worst, 10**14),
    )
    count = 0
    worst = arb(-10)
    for i in range(27 * grid // 100, grid):
        a, b = arb(i) / grid, arb(i + 1) / grid
        discount = weight(1) * a * gain(a)
        s = price(b)
        for m, n in combinations_with_replacement(range(1, 14), 2):
            if n == 1:
                continue
            v = arb(m * n)
            _, bound = envelope(weight(n, m), s / v.sqrt(), arb(0), bits)
            bound -= v.log() + discount
            assert bound < 0, (m, n, i, bound)
            worst = worst.max(bound)
            count += 1
    print("small-pair cells", count, "ceiling in 1e-9", upper_integer(worst, 10**9))


def pairs():
    # Separately verify the signed two-block correction on every bin.
    count = 0
    for k in range(2, 21):
        for a in range(1, k):
            for b in range(1, k + 1 - a):
                for i, j in product(range(1, k + 2), repeat=2):
                    p = sorted([i] * a + [j] * b)
                    passed = any(u <= l for l, u in enumerate(p, 1))
                    s = a + b
                    rhs = int(i <= a) + int(j <= b) + int(max(i, j) <= s)
                    rhs -= int(i <= a and j <= s) + int(i <= s and j <= b)
                    assert int(passed) == rhs
                    count += 1
    print("signed pair identities", count)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions, optionally --fine.")
    transition(bool(sys.argv[1:]))
    pairs()
    print("PASS transition inequalities and two-block identities only")

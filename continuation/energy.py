"""Rigorous enclosures of the scale kernel maximum in power.md.

A discrete second-difference iteration proposes probabilities on an equally spaced grid.  Only
the nonnegative integer counts, outward-rounded kernel and the analytic
interpolation error enter the certificate.
"""

import sys
from fractions import Fraction as F

from flint import arb, ctx, fmpz_poly

Q = 10**29
W = 10**22


def floor(z):
    return int(z.lower().floor().unique_fmpz())


def ceil(z):
    return int(z.upper().ceil().unique_fmpz())


def profile(d):
    return (1 - (-d).exp()) * (-d / (d.exp() - 1)).exp()


def convolve(values, vector):
    n = len(values) - 1
    product = fmpz_poly(values[:0:-1] + values) * fmpz_poly(vector)
    return [int(product[n + i]) for i in range(n + 1)]


def candidates(h):
    """A symmetric discrete equilibrium, used only to select a trial law."""
    n = len(h) - 1
    diff = (
        [0]
        + [
            floor(W * (2 * h[j] - h[j - 1] - h[j + 1]) / (2 * h[1]))
            for j in range(1, n)
        ]
        + [0]
    )
    assert min(diff) >= 0
    a = [W] + [0] * (n - 1) + [W]
    for _ in range(200):
        b = [W] + [x // W for x in convolve(diff, a)[1:-1]] + [W]
        if b == a:
            return a
        a = b
    raise ArithmeticError("trial law did not stabilize")


def enclose(b, n):
    j = arb(b.numerator) / b.denominator
    A = (1 + 2 * j).log() / 2
    delta = A / n
    h = [arb(0)] + [profile(i * delta) for i in range(1, n + 1)]
    counts = candidates(h)
    assert counts == counts[::-1] and min(counts) >= 0
    M = sum(counts)
    assert M > 0
    heights = [floor(a * Q) for a in h]
    for v, a in zip(heights, h):
        assert arb(v) <= a * Q < arb(v + 2)
    vector = convolve(heights, counts)
    assert vector == vector[::-1]
    low = arb(sum(x * y for x, y in zip(vector, counts))) / (2 * Q * M**2)
    high_grid = arb(max(vector) + 2 * M) / (Q * M) - low
    assert 0 < low < high_grid
    if A < 1:
        curvature = 5 * A / (12 * arb(1).exp())
        interior = 5 * A**2 / 24
    else:
        curvature = interior = arb(1)
    high = high_grid + curvature * interior * delta**2 / 8
    base = h[-1] / 4
    assert base < low < high < arb(1) / 2
    # The gap is also checked by a simpler three-atom lower bound.
    bump = h[n // 2] - 2 * base
    gain = bump**2 / (4 * (h[n // 2] - base))
    assert gain > 0 and base + gain < high
    assert floor((low - base) * Q) > 0
    print(
        b,
        n,
        floor(low * Q),
        ceil(high * Q),
        floor((low - base) * Q),
        ceil((high - base) * Q),
    )


def checks(fine):
    ctx.prec = 192 if fine else 144
    # Numerical margins used in the uniform replacement argument.
    r = F(77, 100)
    C = F(1005, 1000)
    H = F(139, 100)
    A = F(1, 200)
    assert 0 < r * H - C and (r * H - C) ** 2 / (2 * (1 - r * r)) > F(52, 10000)
    assert (H**2 - 1) / 2 + A == F(47105, 100000) < F(1, 2) - 3 * A
    v = F(78, 100)
    assert (1 - v * F(1006, 1000)) ** 2 > F(34, 100) ** 2 * (1 - v * v)
    assert F(34, 100) ** 2 / 2 > F(57, 1000) > 5 * A
    assert (1 - r) / (2 * (1 + 2 * r) * (1 + r)) > 5 * A
    print("Arb precision", ctx.prec)
    print("b panels | Gamma lower and upper | increase over endpoints, units 1e-29")
    for b in (F(1, 200), F(1, 20), F(1, 2), F(3, 2), F(10), F(100)):
        enclose(b, 1536 if fine else 768)
    print("PASS scale energies and exponential margins only")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions, optionally --fine.")
    checks(bool(sys.argv[1:]))

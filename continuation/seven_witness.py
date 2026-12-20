"""Seven tests: exact finite comparison with two fixed Gaussian laws.

Use the Plackett formula along two paths. The second run computes the cells
individually. A separate imaginary-factor integral supplies the global-null
witness. Both methods integrate with complex balls.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

from flint import acb, arb, ctx


def real(x):
    return arb(x.numerator) / x.denominator


def cuts(n):
    return [None] + [
        arb(2).sqrt() * (2 * real(F(j, 20 * n))).erfcinv() for j in range(1, n + 1)
    ]


def mixed(fine):
    x = cuts(7)
    a, b = real(F(-459, 1000)), real(F(-347, 1000))
    assert -1 < a < 1 and 1 + a > 2 * b * b

    def kernel(args, analytic):
        total = acb(0)
        # In fine mode first set XY, then adjust both correlations with Z.
        for i, j, k, r, s, w, dr in args:
            if i == 8 or j == 8 or not dr:
                continue
            h = 1 - r * r
            u, v = x[i], x[j]
            face = (-(u * u - 2 * r * u * v + v * v) / (2 * h)).exp() / h.sqrt(
                analytic=analytic
            )
            if k < 8:
                z = x[k] - ((s - r * w) * u + (w - r * s) * v) / h
                var = 1 - (s * s + w * w - 2 * r * s * w) / h
                face *= (z / (2 * var).sqrt(analytic=analytic)).erfc() / 2
            total += dr * face
        return total

    @lru_cache(None)
    def value(i, j, k):
        if i > j:
            return value(j, i, k)
        if min(i, j, k) == 0:
            return arb(0)
        prob = real(
            F(i if i < 8 else 140, 140)
            * F(j if j < 8 else 140, 140)
            * F(k if k < 8 else 140, 140)
        )
        if (i < 8) + (j < 8) + (k < 8) <= 1:
            return prob
        for start, da, db in [(0, a, 0), (a, 0, b)] if fine else [(0, a, b)]:

            def integrand(t, analytic, start=start, da=da, db=db):
                r = start + t * da
                s = t * db
                return kernel(
                    [
                        (i, j, k, r, s, s, da),
                        (i, k, j, s, r, s, db),
                        (j, k, i, s, r, s, db),
                    ],
                    analytic,
                )

            ball = acb.integral(integrand, 0, 1)
            assert ball.is_finite() and ball.imag.contains(0)
            prob += ball.real / (2 * arb.pi())
        return prob

    def payoff(i, j, k):
        if min(i, j, k) == 0:
            return 0
        labels = [i, i, j, j, k, 8 if i <= 2 else 4, 8 if j <= 2 else 4]
        for r in range(7, 0, -1):
            if sum(ell <= r for ell in labels) >= r:
                return 420 * sum(ell <= r for ell in labels[:5]) // r
        return 0

    out = arb(0)
    count = 0
    total = arb(0)
    for i, j, k in product(range(1, 9), repeat=3):
        if fine:
            mass = sum(
                (-1) ** (u + v + w) * value(i - u, j - v, k - w)
                for u, v, w in product((0, 1), repeat=3)
            )
            assert mass > 0
            total += mass
            n = payoff(i, j, k)
        else:
            # Use forward differences for cumulative rectangles.
            n = sum(
                (-1) ** (u + v + w) * payoff(i + u, j + v, k + w)
                for u, v, w in product((0, 1), repeat=3)
                if max(i + u, j + v, k + w) <= 8
            )
            if not n:
                continue
            mass = value(i, j, k)
        out += mass * n / 420
        count += 1
    if fine:
        assert total.contains(1) and total.rad() < arb("1e-22") and count == 512
    else:
        assert count == 50
    print("mixed", count, "cells" if fine else "rectangle terms", out.str(27))
    assert real(F("0.05001877656261")) < out < real(F("0.05001877656263"))
    return out


def all_null(fine):
    n = 7
    r = real(F(-131127, 1000000))
    assert -1 < (n - 1) * r < 0
    sigma = (2 * (1 - r)).sqrt()
    beta = acb(0, (-r).sqrt())
    c = (1 + (n - 1) * r) / (1 - r)
    x = cuts(n)

    def integrand(t, analytic):
        w = [None] + [((u - beta * t) / sigma).erfc() / 2 for u in x[1:]]
        no = [1] * (n + 1)
        for i in reversed(range(n)):
            no[i] = 1 - sum(
                comb(n - i, j - i) * w[j] ** (j - i) * no[j]
                for j in range(i + 1, n + 1)
            )
        return (1 - no[0]) * (-t * t / 2).exp()

    L = 29 if fine else 24
    tail = (L * (c / 2).sqrt()).erfc() / c.sqrt()
    v = acb.integral(integrand, 0, L, abs_tol=arb("1e-27"), rel_tol=arb("1e-27"))
    assert v.is_finite()
    p = v.real * (2 / arb.pi()).sqrt() + arb(0, tail.upper())
    print("all-null", n, "L", L, "tail", tail.str(5), "FDR", p.str(24))
    assert real(F("0.05014394904800")) < p < real(F("0.05014394904801"))
    return p


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and either --fine or no arguments.")
    fine = bool(sys.argv[1:])
    ctx.prec = 192 if fine else 128
    print("Arb bits", ctx.prec)
    p = mixed(fine)
    s = all_null(fine)
    assert p > real(F(1, 20)) and s > real(F(7, 140) + F(164, 1400000))
    print("PASS lower witnesses and separation of the restricted family.")

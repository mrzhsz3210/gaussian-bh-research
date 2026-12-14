"""Initial interval for two duplicate null pairs among six one-sided tests.
The normal-tail comparison is derived in all-levels.md. This script checks
the constants and the matched rectangles for the remaining angular sector.
"""

import argparse
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from flint import arb, ctx

from paired6 import finite, curves, P, quant, need, ball, diffweight
from pair_tools import indicator, costs, price, tables, floorv, maxcost


def constants():
    normal = (2 * arb.pi()).sqrt()
    log3 = arb(3).log()
    c = (arb(64) / 27).log() / normal
    tail = lambda z: (z / arb(2).sqrt()).erfc() / 2
    need(c < ball(F(345, 1000)) and log3 < ball(F(11, 10)), "normal constants")
    need(
        quant(F(1, 600), 3) > ball(F(5, 2)) and quant(F(1, 600), 4) > 2,
        "lower quantiles",
    )
    need((arb(4) / 3).log() < ball(F(2, 3)), "Mills increment")
    need(12 * tail(ball(F(203, 100))) > ball(F(1, 4)), "compact-sector match")
    # Coarse charges. A close direction has b tan(d) < 3/5.
    small = F(7, 58)
    both = F(7, 12) + small
    need(1 + small - F(8, 5) * (1 - 2 * small) < 0, "both signals close to one anchor")
    need(F(8, 5) * both + small - F(8, 5) * (1 - small) < 0, "one close signal")
    need(both - F(8, 5) * (2 - 2 * both) < 0, "no close signal")
    need(2 * (arb(13) / 10).atan() - (arb(6) / 25).atan() > arb.pi() / 2, "wide angle")
    need(1 - 2 * tail(ball(F(9, 50))) > ball(small), "early gate")
    need(
        F(5, 2) - F(9, 50) / F(5, 2) - F(9, 10) * F(13, 10) > F(9, 50),
        "negative cutoff",
    )

    # Bernstein coefficients on 7/4 <= u <= 13/4.
    def poly(t):
        v = 1 + F(6, 125) * t
        k = F(9, 50) + F(9, 10) * t
        return (
            (2 + F(4, 25) * (F(11, 10) - k)) * (t - F(3, 10)) ** 2
            - F(9, 25) * (t - F(3, 10)) * v
            - (k + F(11, 10)) * v * v
        )

    a, b, c1, d = (poly(F(7, 4) + F(i, 2)) for i in range(4))
    coeff = [
        a,
        -F(5, 6) * a + 3 * b - F(3, 2) * c1 + F(1, 3) * d,
        F(1, 3) * a - F(3, 2) * b + 3 * c1 - F(5, 6) * d,
        d,
    ]
    need(min(coeff) > 0, "Bernstein test")

    # Quadratic on the unbounded remainder.
    def poly2(t):
        v = (t - F(3, 10)) / F(289, 250)
        return F(383, 250) * v * v - F(9, 25) * v - F(32, 25) - F(9, 10) * t

    a, b, c1 = (poly2(F(13, 4) + i) for i in range(3))
    need(a > 0 and c1 - 2 * b + a > 0 and 4 * b - c1 - 3 * a > 0, "unbounded quadratic")
    need(F(7, 8) - F(3, 5) - F(7, 10) / (4 * F(7, 4) - F(6, 5)) > 0, "tail separation")
    need(
        arb(2).log() < ball(F(7, 10)) and 4 * (-arb(245) / 128).exp() < ball(F(3, 5)),
        "tail payment",
    )
    print("Bernstein coefficients x 6250000", *[str(v * 6250000) for v in coeff])
    print("PASS initial-interval angular constants and Gaussian tail factors")


@lru_cache(None)
def charge(i, n):
    # g=C(6,6), upper cell edge (i+1)/100. Jensen bounds the angle.
    g1 = F(i + 1, 100)
    z = floorv(2 * quant(g1 / 12, 1) * P)
    need(P < z < 8 * P and 256 <= n <= 512, "positive matched direction")
    t = np.arange(n, dtype=np.int64)
    den = np.maximum(1, z * t)
    num = (345 * P // 1000) * P * n
    need(num + 8 * P * n < 2**62, "direction numerator")
    arr = np.minimum(P, (num + den - 1) // den)
    p0 = max(0, int((1 - g1 / 2) * P))
    return maxcost(arr), maxcost(arr, p0, 2)


def compact(m, fine):
    N = 20000 if fine else 10000
    n = 512 if fine else 256
    w5 = diffweight(m + 5 * indicator(2))
    w10 = diffweight(m + 10 * indicator(2))
    hs = [
        F(0),
        F(1, 10**8),
        F(1, 10**5),
        F(1, 10**4),
        F(1, 2000),
        F(1, 1000),
        F(1, 600),
    ]
    if fine:
        hs = sorted(hs + [(a + b) / 2 for a, b in zip(hs, hs[1:])])
    need(
        hs[0] == 0 and hs[-1] == F(1, 600) and F(231, 100) > F(30, 13),
        "level and match endpoints",
    )
    top = -(10**18)
    for lo, hi in zip(hs, hs[1:]):
        need(lo < hi, "level slab")
        lower = tables(hi, N)[0]
        upper = tables(lo, N)[1]
        need(np.all(lower[:-1] <= upper[1:]), "slab enclosures")
        vals5 = price(w5, lower[:-1], upper[1:])
        vals10 = price(w10, lower[:-1], upper[1:])
        peak = -(10**18)
        for i in range(25, 231):
            col = slice(i * N // 100, (i + 1) * N // 100)
            d1, d2 = charge(i, n)
            two = min(int(np.max(vals10[col])), -i * (P // 100)) + 5 * d1
            three = int(np.max(vals5[col])) + 5 * d2
            peak = max(peak, min(two, three))
        print(
            "h endpoints", lo, hi, "upper excess in units of 1/(30 P)", peak, flush=True
        )
        need(peak < 0, "matched comparison")
        top = max(top, peak)
    print(
        "PASS normalized positive rectangles,",
        len(hs) - 1,
        "slabs,",
        206 * N // 100,
        "fine match cells per slab. Peak",
        top,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fine", action="store_true")
    args = ap.parse_args()
    if args.fine:
        curves.ORDER = 6
        curves.SMALL_PARTS = 32
        curves.J = 1536
    ctx.prec = 160 if args.fine else 112
    m = finite()
    costs(m)
    constants()
    compact(m, args.fine)
    print(
        "PASS initial checks for 0 < q <= 1/100,",
        ctx.prec,
        "bits. See all-levels.md for the angular argument.",
    )


if __name__ == "__main__":
    main()

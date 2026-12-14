"""Control the two-pair upper bound on 1/100 <= q <= 2/3.
Checks use exact integers and rational endpoints, including the comparison
with the concrete 3+3 global-null witnesses. See all-levels.md.
"""

import argparse
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from flint import arb, ctx
from paired6 import finite, window, curves, P, need, quant, ball, diffweight, XY, raw
from pair_tools import indicator, price, ceilv, maxcost, costs


# Negative-correlation table starts at max(0, i+j-1/h) in units of h.
@lru_cache(5)
def angular_tables(h, neg):
    x, y = raw(h, neg)
    if not neg or h <= F(1, 12):
        return x, y
    Z = [max(0, P * (i + j - 1 / h)) for i, j in XY]
    return x + np.array([int(z) for z in Z], dtype=np.int64), y + np.array(
        [-int(-z // 1) for z in Z], dtype=np.int64
    )


def global_witness(q):
    """Normalized lower bound on s6(q)/h, with 3+3 null copies."""
    l, u = angular_tables(q / 6, True)
    # At actual knots, including near rho=0 and rho=-1.
    # Endpoint at x=0 need not be used.
    need(
        int(l.min()) >= -P and int(u.max()) <= 7 * P and np.all(l <= u), "witness scale"
    )
    return max(
        6 * P, 6 * P + int((l[:, XY.index((6, 6))] - 2 * u[:, XY.index((3, 6))]).max())
    )


@lru_cache(16)
def gdata(h, mesh):
    root = (2 * arb.pi()).sqrt()
    ph = [(-(quant(h, k) ** 2) / 2).exp() / root for k in range(1, 5)]
    gamma = (ph[1] - ph[0] + ph[2] - ph[3]) / ball(h) / root
    need(0 < gamma < 1, "increments")
    arr = [P]
    for i in range(1, mesh // 2):
        arr.append(min(P, ceilv(P * gamma / (arb(i) / mesh).tan_pi())))
    arr.extend([0] * (mesh // 2 + 1))
    return np.array(arr, dtype=np.int64)


@lru_cache(None)
def section(a, b, neg):
    return window(a, b, neg)


def slab(M, a, b, step=4, mesh=512):
    need(F(1, 100) <= a < b <= F(2, 3), "endpoints")
    need(b <= F(1, 2) or a >= F(1, 2), "do not straddle 1/2")
    lower = F(global_witness(a))
    if a >= F(1, 2):
        lower *= a / b
    g = gdata(b / 6, mesh)
    need(mesh % 512 == 0 and 256 % step == 0, "tick alignment")
    peak = None
    for neg in (False, True):
        # For each upper price the lower and upper tables use one angle.
        # Chords are ordered by the unsigned half-angle parameter.
        hi = angular_tables(b / 6, neg)[1]
        lo = angular_tables(a / 6, neg)[0]
        need(lo.min() >= -P and hi.max() <= 7 * P and np.all(lo <= hi), "entry scale")
        rawprice = price(diffweight(M), lo, hi)
        only = 190 * P + int(rawprice.max())
        # H is nondecreasing in q. Use the better of two bounds.
        start = angular_tables(b / 6, neg)
        hcost = price(diffweight(M), *start)
        fixed = F(190 * P + int(hcost.max())) * b / a
        only = min(only, fixed)
        if only < 30 * lower or a >= F(1, 2):
            val = only - 30 * lower
            if peak is None or peak[0] < val:
                peak = (val, neg, "plain")
            continue
        k = 4 if neg else 2
        G = indicator(k)
        # Cumulative coefficients use both symmetric copies.
        combo = price(diffweight(M + 5 * G), lo, hi)
        atb = price(diffweight(G), *start)
        # e increases with h. e(k) = mass of opposite pair up to 6
        # in the isolated anchor bin k.  The linear form here gives 2e.
        loangle, hiangle = (256, 512) if neg else (0, 256)
        for l in range(loangle, hiangle, step):
            r = l + step
            ix = section(l, r, neg)
            plain = min(
                190 * P + int(rawprice[ix].max()),
                F(190 * P + int(hcost[ix].max())) * b / a,
            )
            ub = plain
            if plain >= 30 * lower:
                err = min(P, (int(atb[ix].max()) + 1) // 2)
                need(err >= 0, "isolation charge")
                L = l * (mesh // 512)
                D = 2 * P if l == 0 else maxcost(g[:L], P - err, 2)
                ub = min(ub, 180 * P + int(combo[ix].max()) + 5 * D)
                if b <= F(1, 2) and D <= 0:
                    # The signed price lemma gives comparison with either
                    # independence or the 3+3 null witness at the same angle.
                    ub = min(ub, 30 * lower)
            val = ub - 30 * lower
            if peak is None or peak[0] < val:
                peak = (val, neg, l)
    return peak


def levels(fine=False):
    grid = [F(1, 100)]
    for end, num, den in [
        (F(11, 1000), 1, 100),
        (F(1, 2), 18, 1000),
        (F(3, 5), 47, 10000),
        (F(2, 3), 18, 1000),
    ]:
        while grid[-1] < end:
            step = grid[-1] * F(num, den) * (F(9, 10) if fine else 1)
            step = F(int(step * 10**7), 10**7)
            grid.append(min(end, grid[-1] + step))
    return grid


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fine", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    if args.fine:
        curves.ORDER = 6
        curves.SMALL_PARTS = 32
        curves.J = 1536
    ctx.prec = 160 if args.fine else 112
    m = finite()
    costs(m)
    qs = levels(args.fine)
    need(
        qs[0] == F(1, 100) and qs[-1] == F(2, 3) and F(1, 2) in qs,
        "complete level span",
    )
    count = 0
    nonstrict = 0
    top = None
    for a, b in zip(qs, qs[1:]):
        u, neg, idx = slab(
            m, a, b, step=2 if args.fine else 4, mesh=1024 if args.fine else 512
        )
        need(u <= 0, ("failed band", a, b, u))
        if u == 0:
            nonstrict += 1
        if top is None or u > top[0]:
            top = (u, a, b)
        count += 1
        if args.verbose:
            print(
                "Slab",
                a,
                b,
                "largest excess bound x 10^8 rounded up",
                -(-u.numerator // (u.denominator * 30)),
                "negative" if neg else "positive",
                idx,
                flush=True,
            )
    print("Peak upper comparison times 30 x 10^8", *top, "nonstrict slabs", nonstrict)
    print(
        "PASS two exact null pairs, 1/100 through 2/3,",
        count,
        "closed level slabs,",
        ctx.prec,
        "bits",
    )


if __name__ == "__main__":
    main()

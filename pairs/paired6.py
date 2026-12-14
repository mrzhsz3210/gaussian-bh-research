"""Two duplicated null pairs plus two arbitrary monotone alternatives.
This band check only covers the indicated class. See pairs.md for
the reduction and the bounds/four-certificate.md angular quadrature.
The interval modules in the adjacent bounds directory are required.
"""

import argparse
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from pathlib import Path
import sys
import numpy as np
from flint import arb, ctx

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent / "bounds"))
import curves
from curves import P, quant, need, ball
from check_six_three import A, B, XY, raw, diffweight


def finite():
    paths = list(combinations_with_replacement([3, 4, 5], 3))
    paths = sorted(set(paths + [v[::-1] for v in paths]))
    for x, y in product(paths, repeat=2):
        loss = 13
        T = []
        for k in (2, 3, 4):
            a, b = x[k - 2], y[k - 2]
            rank = 4 if max(a, b) <= 4 else (3 if min(a, b) == 3 else 2)
            T.append(rank)
            if rank >= k:
                loss -= 12 // rank
        perfect = loss == 0
        r4 = T[0] != 4 and T[2] == 4
        need(loss >= 1 - int(perfect) + 2 * (1 - int(r4)), "pointwise loss")
        if r4:
            need(any(s[0] > 4 >= s[2] for s in [x, y]), "final switch")
        if perfect:
            need(T == [2, 3, 4], "perfect ranks")
            for s in [x, y]:
                need(s[0] > 3 >= s[1] or s[1] > 4 >= s[2], "switch necessity")

    def single(i):
        return [0, 30, 30, 20, 15, 0, 0, 0][i]

    def score(i, j, a, b):
        v = sorted((i, i, j, j, a, b))
        r = max([0] + [k for k, x in enumerate(v, 1) if x <= k])
        return (60 * int(i <= r) + 60 * int(j <= r)) // max(1, r)

    need(sum(single(i) for i in range(1, 7)) == 95, "single total")
    M = np.zeros((6, 6), dtype=np.int64)
    for i, j in product(range(1, 8), repeat=2):
        big = max(score(i, j, a, b) for a, b in product(range(1, 8), repeat=2))
        if max(i, j) == 7:
            need(big == single(min(i, j)), "isolation")
        else:
            M[i - 1, j - 1] = big - single(i) - single(j)
    print(
        "Finite audit", 7**4, "labelled cells,", len(paths) ** 2, "monotone path pairs"
    )
    # Symmetrize one close pair while leaving the four other bins fixed.
    caps = [0, 0, 0, 15, 24, 20]
    for j, cap in enumerate(caps, 1):

        def adverse(z):
            def value(i, k):
                v = [i, k, *z]
                rk = max([0] + [m for m, t in enumerate(sorted(v), 1) if t <= m])
                return 60 * sum(x <= rk for x in v[:4]) // max(rk, 1)

            return 2 * value(j, j + 1) - value(j, j) - value(j + 1, j + 1)

        need(
            max(adverse(z) for z in product(range(1, 8), repeat=4)) == cap,
            "adjacent symbol cost",
        )
    print("PASS six adjacent-pair constants,", 6 * 7**4, "labelled configurations")
    return M


def switch_table(n):
    root = (2 * arb.pi()).sqrt()
    ph = [(-(quant(B, k) ** 2) / 2).exp() / root for k in range(1, 5)]
    delta = (ph[1] - ph[0] + ph[2] - ph[3]) / ball(B)
    need(0 < delta / root < ball(F(142, 1000)), "spacing")
    print("Switch coefficient", str((delta / root).str(12)), "< 0.142")
    arr = [P]
    for j in range(1, n // 2):
        val = arb(142 * P) / 1000 / (arb(j) / n).tan_pi()
        arr.append(min(P, int(val.upper().ceil().unique_fmpz())))
    arr += [0] * (1 + n // 2)
    need(len(arr) == n + 1 and all(x >= y for x, y in zip(arr, arr[1:])), "directions")
    return np.array(arr, dtype=np.int64)


def rebate(a, g):
    # Simultaneously upper-bound the two G values for one signal.
    # Only lower bounds on the two angles are needed.
    n = len(g) - 1
    need(n % 512 == 0, "direction grid")
    L = a * (n // 512)
    x = g[:L]
    y = x[::-1]

    def fee(u):
        return np.minimum(u[:, None], u[None, :]) - 2 * np.maximum(
            0, 7 * P // 10 - u[:, None] - u[None, :]
        )

    return int(np.max(fee(x) + fee(y)))


def window(low, high, neg):
    need(
        0 <= low < high <= 512 and (high <= 256 if not neg else low >= 256),
        "correlation range",
    )
    x = curves.knots()

    def position(k, up):
        if k == 0:
            return 0
        if k == 256:
            return len(x) - 1
        arg = (arb(k) / 1024).tan_pi()
        k = next(i for i, t in enumerate(x) if ball(t) > arg)
        need(0 < k < len(x) and ball(x[k - 1]) < arg < ball(x[k]), "angle crossing")
        return k if up else k - 1

    if neg:
        low, high = 512 - high, 512 - low
    return slice(position(low, False), position(high, True) + 1)


def solve(m, g, a, b, step, emit):
    best = F(-100)
    records = []
    for neg in [False, True]:
        lo = raw(a, neg)[0]
        hi = raw(b, neg)[1]
        need(
            int(lo.min()) >= -P and int(hi.max()) <= 7 * P and np.all(lo <= hi),
            "chord ranges",
        )
        k = 4 if neg else 2
        delta = np.zeros(len(XY), dtype=np.int64)
        delta[XY.index((k, 6))] = 1
        delta[XY.index((k - 1, 6))] = -1

        def total(coeff):
            need(7 * P * sum(abs(int(v)) for v in coeff) < 2**62, "dot product")
            return hi @ np.maximum(coeff, 0) + lo @ np.minimum(coeff, 0)

        raw_cost = total(diffweight(m))
        active_cost = total(diffweight(m) + 10 * delta)
        err = total(delta)
        marks = [0] + list(range(180, 321, step)) + [512]
        need(256 in marks and 320 in marks and sorted(set(marks)) == marks, "coverage")
        for left, right in zip(marks, marks[1:]):
            if neg != (left >= 256):
                continue
            ix = window(left, right, neg)
            plain = F(19, 3) + F(int(raw_cost[ix].max()), 30 * P)
            if left == 0:
                bound = plain
                charge = 0
            else:
                need(int(err[ix].max()) <= 3 * P // 10, "common isolation probability")
                charge = rebate(left, g)
                bound = F(6) + F(int(active_cost[ix].max()) + 5 * charge, 30 * P)
                bound = min(bound, plain)
            best = max(best, bound)
            records.append((bound, left, right, charge))
            if emit:
                print(
                    "Angle band",
                    left,
                    right,
                    "raw",
                    -(-plain.numerator * P // plain.denominator),
                    "bound",
                    -(-bound.numerator * P // bound.denominator),
                    "rebate cost",
                    charge,
                )
    need(
        records[0][1] == 0
        and records[-1][2] == 512
        and all(x[2] == y[1] for x, y in zip(records, records[1:])),
        "full angle interval",
    )
    print(
        "Slab",
        a,
        b,
        "bands",
        len(records),
        "largest upper FDR/h x 10^8 rounded up",
        -(-best.numerator * P // best.denominator),
        "angle band",
        max(records)[1:3],
    )
    return best


def almost():
    u = ball(B)
    normal = 1 / (2 * arb.pi()).sqrt()

    def phi(z):
        return normal * (-z * z / 2).exp()

    eps = arb(1) / 10**6
    theta = (1 - eps).acos()
    # A gap of two or more bins requires two thresholds to be crossed.
    density = phi(quant(B, 6))
    gap = ball(A) / density
    sd = (2 * eps).sqrt()
    need(gap / sd > 50, "nonadjacent threshold spacing")
    remote = 2 * (-(arb(50) ** 2) / 2).exp()
    near = (
        sum(t * phi(quant(B, i)) for i, t in enumerate((0, 0, 0, 15, 24, 20), 1)) / 120
    )
    total = 4 * normal * theta * near + 2 * remote
    excess = total + 42 * u / 10000
    print(
        "Two-pair approximation charge",
        total.str(12),
        "overall excess upper expression",
        excess.str(12),
    )
    need(
        total < ball(F(101, 10**6)) and excess < ball(F(136, 10**6)),
        "almost duplicate bound",
    )
    print(
        "PASS both pair correlations >= 0.999999, FDR < q+0.000136 < the published global-null lower bound."
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fine", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--parts", type=int, default=1)
    args = parser.parse_args()
    need(1 <= args.parts <= 64, "slabs")
    ctx.prec = 160 if args.fine else 112
    if args.fine:
        curves.J = 1536
        curves.ORDER = 6
        curves.SMALL_PARTS = 32
    g = switch_table(1024 if args.fine else 512)
    m = finite()
    knots = [A + (B - A) * i / args.parts for i in range(args.parts + 1)]
    top = max(
        solve(m, g, a, b, 2 if args.fine else 4, args.verbose)
        for a, b in zip(knots, knots[1:])
    )
    print(
        "Maximum",
        top,
        "ratio FDR/h rounded upward x 10^8",
        -(-top.numerator * P // top.denominator),
    )
    need(top < F(60042, 10000), "target FDR/h")
    need((top - 6) * B < F(144, 10**6), "compare to the published example")
    print(
        "PASS for K=6 with four true nulls forming two identical pairs throughout 0.049900 <= q <= 0.050117."
    )
    almost()


if __name__ == "__main__":
    main()

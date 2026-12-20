"""Simes upper and mixed lower certificates. Run python -B compare.py [--fine]."""

import sys
from fractions import Fraction as F

from flint import ctx

from blocks import bernstein, best_simple
from global_bound import constants, global_ratio


def down(x):
    return x * 10**9 // 1


def up(x):
    return -down(-x)


def check(fine):
    ctx.prec = 160 if fine else 100
    print("Arb bits", ctx.prec, "ratio units 1e-9")
    print(
        "Rows give k, blocks, size, fillers, upper, elementary lower, polynomial lower"
    )
    ranges = [
        (50, range(8, 32)),
        (52, range(8, 29)),
        (55, range(8, 27)),
        (60, [8, 10] + list(range(12, 22))),
        (65, [10] + list(range(12, 19))),
        (68, [10, 12, 13, 15, 16]),
        (80, [12]),
        (86, [8]),
    ]
    for permil, ks in ranges:
        p = F(permil, 1000)
        u, v = constants(max(ks), p, fine)
        print("p", p, "k_max", max(ks), "orientation", up(u), "triangle", up(v))
        margins = []
        for k in ks:
            high = global_ratio(k, p, u, v)
            low, r, n = best_simple(k, p)
            poly = min(bernstein(k, r, n, p))
            print(k, r, n, k - r * (n + 1), up(high), down(low), down(poly))
            if permil == 50:
                assert low > high + F(4, 1000)
                assert poly > high + F(8, 1000)
                if k == 8:
                    assert high < F(1024, 1000)
            if permil == 86:
                assert k == 8
                poly = F(21, 20)
                print("Using the two opposite groups, lower", down(poly))
            assert poly > high
            margins.append(down(poly - high))
        print("Minimum certified gap in units of 1e-9", min(margins))
    print("PASS range comparisons")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))

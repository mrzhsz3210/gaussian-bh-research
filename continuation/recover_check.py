"""Finite checks for recovery.md and recovery-mixed.md.

Ratios in the output are scaled by 10^9 and rounded outwards.
No finite loop here asserts the general analytic reduction.
"""

import sys
from fractions import Fraction
from math import gcd

from flint import arb, ctx

U = 10**9


def ceiling(x):
    v = int((x * U).upper().ceil().unique_fmpz())
    assert arb(v) / U > x
    return v


def height(p):
    t = arb(2).sqrt() * (2 * p).erfcinv()
    den = (-t * t / 2).exp() / (2 * arb.pi()).sqrt()
    assert t > 1 and (t / arb(2).sqrt()).erfc().overlaps(2 * p)
    ans = t * den / p
    assert t * t < ans < t * t + 1
    return ans


def entropy(d):
    assert 0 < d < 1
    return -d * d.log() - (1 - d) * (1 - d).log()


def rank_checks(limit):
    # The only x's needed for these finite examples are the division
    # points x=i/(i+j), since each threshold has finitely many jumps.
    ntests = 0
    for n in range(1, limit + 1):
        for m in range(limit + 1 - n):
            area = arb(0)
            prev = arb(1)
            cuts = sorted(
                {
                    (i // gcd(i, j), (i + j) // gcd(i, j))
                    for i in range(1, n + 1)
                    for j in range(m + 1)
                },
                key=lambda z: -Fraction(*z),
            )
            assert cuts[0] == (1, 1)
            for m0, (u, v) in enumerate(cuts):
                b = arb(u) / v
                if m0:
                    assert prev > b
                prev = b
                nxt = (
                    arb(cuts[m0 + 1][0]) / cuts[m0 + 1][1]
                    if m0 + 1 < len(cuts)
                    else arb(0)
                )
                d = [min(k + m, k * v // u) for k in range(n + 1)]
                area += (b - nxt) * d[1]
                for k in range(1, n + 1):
                    assert k <= d[k] <= min(k + m, k * d[1] + k - 1)
                    assert d[k - 1] < d[k]
                    for l in range(k):
                        assert k * d[k - l] >= (k - 2 * l) * d[k]
                        ntests += 1
            assert area.overlaps(sum(arb(1) / j for j in range(1, m + 2)))
    print("PASS integer cutoffs and first area", limit, ntests)


def main(fine):
    ctx.prec = 192 if fine else 128
    C = 2 * arb(2).exp()
    assert C < 20
    y = (arb(5) / 2).sqrt()
    assert y * (-y * y / 2).exp() / (2 * arb.pi()).sqrt() / (1 + y * y) > arb(1) / 20
    l = arb(2).log()
    assert 4 * l * (1 + l / 2) < 4
    rank_checks(31 if fine else 23)
    print("one-sided nulls, K=10^j, q=10^-k, ceil(P/q) in units 1e-9")
    for k, j in [(4, 4), (6, 6), (6, 12), (8, 64), (10, 10000)]:
        q = arb(1) / 10**k
        B = arb(10).log() * j
        # Use the elementary height bound for extremely large exponents.
        lam = 1 + 2 * (arb(2 / q).log() + B) if j > 1000 else height(q / arb(10) ** j)
        d = C * q
        bound = 1 + B * d + lam * entropy(d)
        print(j, k, ceiling(bound))
    print(
        "arbitrary alternatives, one-sided truths, n, m, k, floor, ceil (FDR/a, 1e-9)"
    )
    for n, m, k in [(10**4, 1, 6), (10**8, 4, 8), (10**12, 99, 10)]:
        q = arb(1) / 10**k
        h = q / (n + m)
        lam = height(h)
        B = h * n * (m + 1)
        b = C * B
        assert b < 1
        H = sum(arb(1) / j for j in range(1, m + 2))
        print(n, m, k, -ceiling(-H + B), ceiling(H + 4 * lam * b * (3 - 2 * b.log())))
    print("PASS recovery bounds and examples", ctx.prec)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and only optional --fine.")
    main(bool(sys.argv[1:]))

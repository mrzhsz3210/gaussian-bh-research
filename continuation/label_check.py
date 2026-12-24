"""Finite, exact regression checks for counting.md and labels.md.

This tests the choice of strict margins, an auxiliary code count, and
integer checkpoint algebra. It does not verify asymptotic probability bounds.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil, comb


def choose(c, eps):
    # Rational choices strictly inside the open constraints.
    n = 10
    while True:
        w = 2 * (c + 1) - F(1, n)
        nu = w * c / (c + 1)
        beta, rate = 1 + F(2, n), 1 + F(1, n)
        sigma = (w - 2 * beta) ** 2 / (8 * w)
        if nu > 2 * beta:
            a = rate / sigma
            if a * beta < 4 * (c + 1) / c**2 + eps / 2:
                break
        n *= 10
    alpha0 = F(1, 2) + beta / w
    assert (1 - alpha0) ** 2 * w / 2 == alpha0**2 * w / 2 - beta == sigma
    assert a * sigma > 1 and a * nu / 2 > 1
    dist = F(1, 3 * n)
    tau = (nu - 2 * beta) / (100 * nu)
    alpha = 1 - tau
    assert 1 < rate < (1 - dist) * beta < beta < nu / 2
    assert 0 < 3 * tau < 1 and 0 < alpha < 1
    assert (alpha - alpha**2 / 2) * nu > beta
    zeta = ((1 - 3 * tau) ** 2 * nu / 2 - beta) / 2
    assert zeta > 0
    m = ceil(max(12 / (tau**2 * dist**2 * a * nu), 6 / (a * dist * zeta)))
    assert tau**2 * dist**2 * m * a * nu / 2 > 5
    assert a * zeta * dist * m > 5
    return F(5, 2) + a * beta, m


def code_test():
    cases = 0
    for m, q, dist in [(3, 4, 2), (4, 3, 2), (5, 2, 3), (6, 2, 3)]:
        words = list(product(range(q), repeat=m))

        def gap(u, v):
            return sum(a != b for a, b in zip(u, v))

        code = []
        for v in words:
            if all(gap(u, v) >= dist for u in code):
                code.append(v)
        volume = sum(comb(m, i) * (q - 1) ** i for i in range(dist))
        assert len(code) * volume >= q**m and volume <= 2**m * q**dist
        for u in code:
            for w in (F(1, 17), F(1, 3), F(1, 2)):
                exact = sum(w ** gap(u, v) for v in words)
                assert (
                    sum(w ** gap(u, v) for v in code) <= exact == (1 + (q - 1) * w) ** m
                )
                assert exact <= (1 + q * w) ** m
                cases += 1
    return cases


def rounding_test():
    cases = 0
    for den in range(1, 29):
        for i in range(5 * den + 1):
            y = F(i, den)
            # Use a midpoint in each interval on which the rounded count is constant.
            grid = [int(y + F(2 * k + 1, 2 * den)) for k in range(den)]
            assert F(sum(grid), den) == y
            assert max(grid) <= ceil(y)
            assert sum((a - y) ** 2 for a in grid) / den <= F(1, 4)
            cases += 1
    return cases


def ledger():
    # A toy instance. Express all p-values as multiples of q/K, plus a
    # sentinel for values above q. The thresholds below are synthetic.
    K = 62
    ranks = (9, 22, 46)
    next_rank = ranks[1:] + (K + 1,)
    over = (2, 1, 2)
    weight = (1, 2, 3)
    capacity = (4, 5, 6)
    planned = [k - 1 + w * o for k, w, o in zip(ranks, weight, over)]
    tested = 0
    for missing in product(*(range(c + 1) for c in capacity)):
        alt = []
        for j, k in enumerate(ranks):
            new = planned[j] - len(alt)
            w = weight[j]
            assert new >= w * capacity[j]
            alt.extend([next_rank[j]] * (missing[j] * w))
            alt.extend([k] * (new - missing[j] * w))
        alt.extend([K + 1] * (K - 4 - len(alt)))
        assert len(alt) == K - 4
        for other in combinations_with_replacement([1, 9, 13, 23, 43, 48, K + 1], 3):
            truth = (9, *other)
            freq = Counter(alt + list(truth))
            direct = 0
            hits = 0
            for r in range(1, K + 1):
                hits += freq[r]
                if hits >= r:
                    direct = r
                j = sum(k <= r for k in ranks) - 1
                if j < 0:
                    continue
                add = sum(x <= r for x in other)
                assert hits == ranks[j] + weight[j] * (over[j] - missing[j]) + add
                if missing[j] > over[j] and add < weight[j]:
                    assert hits < r
            sorted_bh = max(
                [0] + [i for i, x in enumerate(sorted(alt + list(truth)), 1) if x <= i]
            )
            assert direct == sorted_bh
            if missing[0] <= over[0]:
                assert direct >= ranks[0]
            tested += 1
    return tested


def spacing():
    prev_lo = prev_hi = 1
    for v in range(512):
        base = 32768 * 2**v
        count = (v + 1) ** 2
        lo = base // count
        hi = (base + count - 1) // count
        assert 2 * count * lo >= base and count * hi <= 2 * base
        if v:
            assert lo * 4 >= prev_hi and hi <= 4 * prev_lo
        prev_lo, prev_hi = lo, hi
    return 512


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    for c in (F(101, 100), F(6, 5), F(2), F(5), F(20), F(1000)):
        eps = F(1, 100)
        achieved, m = choose(c, eps)
        limit = F(5, 2) + 4 * (c + 1) / c**2
        printed = F(ceil(achieved * 10**6), 10**6)
        assert limit < achieved <= printed < limit + eps
        print(
            "c",
            c,
            "coefficient limit",
            limit,
            "example upper",
            printed,
            "block length",
            m,
        )
    print("finite code sums", code_test())
    print("rounding identities", rounding_test())
    print("rank instances", ledger())
    print("dyadic bands", spacing())
    print("PASS exact finite checks only")


if __name__ == "__main__":
    main()

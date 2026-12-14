"""Finite and local checks for four tests. This file does not check the missing 664 rows."""

from fractions import Fraction as F
from itertools import combinations, product

from flint import arb, ctx


def need(value, label):
    if not value:
        raise ArithmeticError(label)


def fdp(bins, n):
    last = max([0] + [rank for rank, b in enumerate(sorted(bins), 1) if b < rank])
    return F(sum(b < last for b in bins[:n]), max(last, 1))


def main():
    ctx.prec = 144
    pi = arb.pi()
    normal = (2 * pi).sqrt()
    tail = lambda x: (x / arb(2).sqrt()).erfc() / 2
    need(tail(arb(1)) > arb(1) / 10 and tail(arb(19) / 10) > arb(1) / 40, "quantiles")
    prices = (8, 8, 8, 6, 0)
    costs = (6, 3, 2, 0, 0)
    top = [[F() for _ in range(5)] for _ in range(5)]
    for b in product(range(5), repeat=4):
        v = fdp(b, 1)
        need(v <= (F(1, b[0] + 1) if b[0] < 4 else 0), "one null")
        v = fdp(b, 2)
        i, j = b[:2]
        top[i][j] = max(top[i][j], 6 * v)
        cap = (
            costs[i]
            + costs[j]
            - 6 * int(i == j == 0)
            + int({i, j} == {2, 3})
            + 3 * int(i == j == 3)
        )
        need(6 * v <= cap, "two nulls")
        v = fdp(b, 3)
        price = sum(prices[x] for x in b[:3])
        for i, j in combinations(b[:3], 2):
            price += 24 * int(abs(i - j) >= 2) - 3 * int({i, j} == {3, 4})
        need(24 * v <= price, "three nulls, near-diagonal price")
        if b[0] == b[1] == b[2]:
            score = F(3, 4) * int(b[0] < 4) if b[3] < 4 else F(int(b[0] < 3))
            need(v == score, "attainment calculation")
    need(
        top
        == [
            [6, 6, 6, 6, 6],
            [6, 6, 4, 3, 3],
            [6, 4, 4, 3, 2],
            [6, 3, 3, 3, 0],
            [6, 3, 2, 0, 0],
        ],
        "two-null maxima",
    )
    need(F(11, 12) + F(5, 960) == F(59, 64) < F(15, 16), "two-null gap")
    need(3 * sum(prices[:4]) == 24 * F(15, 4), "expectation")
    need((-arb(1) / 512).exp() / (16 * normal) > arb(1) / 50, "angle cutoff")
    need(2 - (arb(10) / 19 / 16) ** 2 / 4 > arb(199) / 100, "cotangent")
    need(arb(995) / 1000 * (arb(4) / 3).log() > arb(28) / 100, "gap exponent")
    need(
        12 * (arb(1) / 512 - (16 * arb(28) / 100) ** 2 / 2).exp() < arb(1) / 10,
        "nonadjacent mass",
    )
    print("PASS four-test scores, all 625 labelled bins. Includes ties at BH thresholds.")
    print("PASS elementary bounds for one or two nulls and the near-diagonal constants.")
    # The published summary of the proposed general calculation supplies only
    # these seven totals and maxima. Their arithmetic is a consistency check.
    counts = [5, 259, 60, 60, 60, 100, 120]
    maxima = [
        22288784028054,
        22479186003241,
        22155074336260,
        21850491700608,
        21957738755421,
        22449099636764,
        22323476170874,
    ]
    target = 15 * 600000 * 10**7 // 4
    need(sum(counts) == 664 and sum(counts) * 5**4 == 415000, "reported row counts")
    need(max(maxima) < target, "reported summary maxima")
    print("PASS arithmetic of the seven reported summaries. Individual row inputs unavailable.")
    print("Run check_prices.py for the separate 875-row continuous reconstruction.")


if __name__ == "__main__":
    main()

"""A spectral necessary condition for seven-test inflation at five percent.

Depends on the path bounds in nonpositive.py, including the moderate
correlation computation. Run reproduce.py for the complete chain.
"""

import sys
from fractions import Fraction as F

import numpy as np
from flint import arb, ctx

from global_bound import ceil, density, quantile, real, tail
from jumps import overlap_terms
from nonpositive import OFFSET, SLOPE, H, S, concentration


def dynamic(a, limit, count):
    # a holds upper costs over bins. State is remaining integer budget.
    assert len(a) == limit + 1 and 0 <= int(min(a)) <= int(max(a)) <= S
    dp = np.zeros(limit + 1, dtype=np.int64)
    for _ in range(count):
        dp = np.array(
            [np.max(a[: i + 1] + dp[i::-1]) for i in range(limit + 1)], dtype=np.int64
        )
    return dp


def fees(n, g, N, scores):
    m = 7 - n
    budget = int((1 + g) * N)
    a = np.asarray(scores + [scores[-1]] * (budget + 1 - len(scores)), dtype=np.int64)
    assert len(a) == budget + 1
    rest = dynamic(a, budget, n - 1)
    pivot = 81 * N // 100
    gamma = real(g)
    high = 0
    for i in range(pivot, N + 1):
        extra = (gamma + ((1 + gamma) * real(F(N - i, N))).sqrt()) ** 2
        left = min(budget - i, ceil(extra, N))
        assert left >= 0
        high = max(high, int(a[i]) + int(rest[left]))
    if m == 3:
        low = n * OFFSET + SLOPE * (1 + g)
    else:
        # If all x<=0.9, we may stop increasing the prices at the pivot.
        b = a.copy()
        b[pivot:] = a[pivot]
        low = F(int(dynamic(b, budget, n)[budget]), S)
    return max(low, F(high, S))


def inflation(n, g, cuts):
    t = quantile(F(1, 20))
    z = quantile(H)
    gamma = real(g)
    assert 1 / (1 - gamma**2) + z * density(z) / real(H) < 8
    pair = 1 + ((8 * gamma).exp() - 1) / (n - 1)
    answer = [F(ceil(pair, S), S)]
    for j, c in enumerate(cuts, 3):
        c = arb(c) / 1000
        assert 0 < gamma < c < 1 - gamma
        V = 1 + gamma
        a = (V - c) / (1 - gamma - c)
        b = (V + c) / (1 - gamma + c)
        good = (a * b) ** (arb(j) / 4) * (tail(z / V.sqrt()) / real(H)) ** j
        bad = tail(t * (2 / (V - c)).sqrt()) / real(H) ** j
        answer.append(F(ceil(good.max(bad), S), S))
    assert len(answer) == n - 1
    return answer


# n, upper norm, cuts for subset sizes j=3,...,n.
RANGES = [
    (4, F(3, 1000), (785, 845)),
    (5, F(7, 100), (825, 887, 917)),
    (6, F(3, 40), (827, 889, 916, 924)),
]
FIVE = [
    (4, F(1, 100), (790, 851)),
    (5, F(2, 25), (829, 890, 914)),
    (6, F(2, 25), (829, 890, 914, 919)),
]


def check(fine):
    ctx.prec = 160 if fine else 100
    N, L = (6000, 600) if fine else (4000, 480)
    print("Arb bits", ctx.prec, "N", N, "L", L)
    print("Each row: n, gamma, per signal, overlap, FDR / h ceiling in 1e-9")
    prices = {m: concentration(m, N, L) for m in (1, 2, 3)}
    for interval in (True, False):
        print("0 < q <= 1/20" if interval else "q = 1/20")
        for n, g, cuts in RANGES if interval else FIVE:
            factors = inflation(n, g, cuts)
            cost = fees(n, g, N, prices[7 - n])
            delta = sum(x * y for x, y in zip(overlap_terms(n), factors))
            v = n + (7 - n) * cost + delta
            print(n, g, float(cost), float(delta), -((-v * S) // 1))
            target = F(7) if interval else F("0.05014394904800") * 140
            assert v < target, (n, g, float(v), float(target))
    print("PASS weak positive correlations")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))

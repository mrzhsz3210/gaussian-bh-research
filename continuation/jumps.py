"""Finite parts of the nonpositive-correlation proof for seven tests.

No probability library, optimization solver or NumPy is used here.
All dynamic programs below use exact integer or rational arithmetic.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, pairwise, product
from itertools import combinations_with_replacement as cr
from math import comb, factorial, prod


def vertices(m, p):
    """Vertices of the penalty arrangement when 0<p<m<=3."""
    assert 1 <= p < m <= 3
    peaks = [F(j - 1, j) for j in range(2, m + 2)]
    coords = {F(j - k, j) for j in range(2, m + 2) for k in range(1, j + 1)}
    if p == 1:
        return [(x,) for x in sorted(coords)]
    # Nonvertical lines c2=slope*c1+offset, including the diagonal.
    lines = {(x / y, F(0)) for x, y in product(peaks, repeat=2)}
    lines.update((F(j, k), 1 - F(j, k)) for j, k in product(range(2, m + 2), repeat=2))
    lines.update((F(0), x) for x in coords)
    points = {(x, a * x + b) for x in coords for a, b in lines}
    for (a, b), (u, v) in combinations(lines, 2):
        if a != u:
            x = (v - b) / (a - u)
            points.add((x, a * x + b))
    return sorted((x, y) for x, y in points if 0 <= x <= y <= F(m, m + 1))


def charge(r, t):
    return min(t, 1) - min(t / r, 1)


def paths(m, fees):
    """All allowable monotone sequences with changes at breakpoints."""
    p = len(fees)
    end = m + 1
    ranks = range(2, m + 2)
    cuts = set(map(F, range(end + 1)))
    for x, j in product(fees, ranks):
        if x <= F(j - 1, j):
            cuts.update((x * j / (j - 1), j * (1 - x)))
    nodes = sorted(cuts)
    # A state gives the number of changes on each coordinate. Passing
    # switches start with no passes, adverse switches with all passes.
    states = list(product(range(m + 1), repeat=m))
    rank = {}
    for state in states:
        last = 1
        for j in ranks:
            count = sum(x >= end + 1 - j for x in state[:p]) + sum(
                x <= j - 2 for x in state[p:]
            )
            if count + 1 >= j:
                last = j
        rank[state] = last
    dp = {s: F(0) for s in states}
    for t, u in pairwise(nodes):
        for state in states:
            for i, x in enumerate(state):
                if x == 0:
                    continue
                if i < p and charge(end + 1 - x, t) > fees[i]:
                    continue
                predecessor = state[:i] + (x - 1,) + state[i + 1 :]
                dp[state] = max(dp[state], dp[predecessor])
        for state in states:
            if u <= rank[state]:
                dp[state] += (u - t) / rank[state]
    return max(dp.values())


def path_checks():
    for m, p, expected in ((2, 1, 4), (3, 1, 6), (3, 2, 45)):
        pts = vertices(m, p)
        assert len(pts) == expected
        slack = min(1 + sum(c) - paths(m, c) for c in pts)
        print(
            "Mixed paths, m =",
            m,
            "favorable =",
            p,
            "vertices =",
            len(pts),
            "slack =",
            slack,
        )
        assert slack >= 0


def difference(nulls, signals):
    """Actual FDP minus the sum of contributions with other nulls absent."""
    labels = sorted(nulls + signals)
    rank = max([0] + [j for j, x in enumerate(labels, 1) if x <= j])
    actual = F(sum(x <= rank for x in nulls), max(1, rank))
    base = max([1] + [j for j, x in enumerate(signals, 2) if x <= j])
    return actual - F(sum(x <= base for x in nulls), base)


def multiplicity(values):
    return factorial(len(values)) // prod(
        factorial(values.count(x)) for x in set(values)
    )


@lru_cache(None)
def overlap_terms(n):
    # A sorted tuple of the labels at most 7 specifies every null state.
    # Remove amounts already paid by smaller subsets at every order.

    m = 7 - n
    prices = {}
    result = []
    count = 0
    for j in range(n + 1):
        cost = F(0)
        for active in cr(range(1, 8), j):
            labels = active + (8,) * (n - j)
            worst = max(difference(labels, signals) for signals in cr(range(1, 9), m))
            count += comb(7 + m, m)
            if j <= 1:
                assert worst == 0
                continue
            paid = sum(
                prices[t] for size in range(2, j) for t in combinations(active, size)
            )
            unit = max(F(0), worst - paid)
            assert paid + unit >= worst
            prices[active] = unit
            cost += multiplicity(active) * unit
        if j >= 2:
            result.append(comb(n, j) * cost / F(140) ** (j - 1))
    assert count == comb(7 + n, n) * comb(7 + m, m)
    print("n =", n, "sorted states", count, "terms", *[str(z) for z in result])
    return tuple(result)


def overlaps(n):
    total = sum(overlap_terms(n))
    print("n =", n, "overlap / h <=", total, "=", float(total))
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    path_checks()
    for n in (4, 5, 6):
        assert overlaps(n) < {4: F(2, 5), 5: F(45, 100), 6: F(37, 100)}[n]
    print("PASS jump and overlap checks")

"""Finite proof of the deterministic one-true-null inequality for 1 to 3 alternatives.
Tests affine pieces of the entire ordered-cut polytope, not just integer cutoffs.
"""

from itertools import combinations_with_replacement, product
from math import comb, factorial, lcm

import numpy as np


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def orders(remaining, prefix=()):
    if not any(remaining):
        yield prefix
        return
    for i, x in enumerate(remaining):
        if x:
            yield from orders([n - int(j == i) for j, n in enumerate(remaining)], prefix + (i,))


def check(m):
    L = m + 1
    d = m * m
    unit = lcm(*range(1, L + 1))
    vertices = np.array(list(combinations_with_replacement(range(L + 1), d)), dtype=np.int64)
    floors = np.array(list(combinations_with_replacement(range(L), d)), dtype=np.int64)
    inc = (
        (vertices[None, :, :] >= floors[:, None, :])
        & (vertices[None, :, :] <= floors[:, None, :] + 1)
    ).all(2)
    require(inc.any(1).all(), "cell without vertex")
    # F[j,x] = [1-x/j]+ - [1-x]+ at integer x, in units of 1/unit.
    F = np.array(
        [[0] * (L + 1)]
        + [
            [max(0, unit - x * (unit // j)) - max(0, unit - x * unit) for x in range(L + 1)]
            for j in range(1, L + 1)
        ],
        dtype=np.int64,
    )
    paths = 0
    cases = 0

    def rank(first):
        # BH with a single p=0. Threshold 1 for alternatives is irrelevant.
        b = sorted([1] + first)
        return max(i for i, x in enumerate(b, 1) if x <= i)

    for neg in range(m + 1):
        for order in orders([m] * m):
            paths += 1
            first = [L + 1] * neg + [2] * (m - neg)
            payoff = np.zeros(len(vertices), dtype=np.int64)
            choices = [[] for _ in range(neg)]
            before = rank(first)
            for i, b in enumerate(order):
                first[b] += -1 if b < neg else 1
                after = rank(first)
                x = vertices[:, i]
                payoff += F[after, x] - F[before, x]
                if b < neg:
                    choices[b].append(F[first[b], x])
                before = after
            require(first == [2] * neg + [L + 1] * (m - neg), "rank order")
            # Find one choice of one fee per decreasing alternative per affine cell.
            # The same choice must work simultaneously at ALL vertices of that cell.
            missing = np.ones(len(floors), dtype=bool)
            for chosen in product(*choices):
                bad = payoff > sum(chosen)
                missing &= inc[:, bad].any(1)
                if not missing.any():
                    break
            require(not missing.any(), (m, neg, order, floors[missing][:3]))
            cases += len(floors)
    require(
        paths == (m + 1) * factorial(d) // factorial(m) ** m and len(floors) == comb(d + L - 1, d),
        "cardinalities",
    )
    print(
        "PASS gates",
        m,
        "orders with signs",
        paths,
        "integer vertices per order",
        len(vertices),
        "affine cells",
        cases,
        flush=True,
    )
    return cases


if __name__ == "__main__":
    total = sum(check(m) for m in range(1, 4))
    print("PASS gates total cells", total)

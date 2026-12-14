"""Exhaustive rational cross-check of both payoff polynomials in verify.py."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod

from verify import scores

assert __debug__


def enumerate_payoffs(n, m, L, masses):
    # Bin t means first passing at rank t. Bin L+1 never passes up to L.
    payoff = [Fraction(0)] * (L + 2)
    for bins in combinations_with_replacement(range(1, L + 2), n):
        counts = [sum(t <= j for t in bins) for j in range(L + 1)]
        if counts[L] > L - m:
            continue
        copies = factorial(n) // prod(factorial(v) for v in Counter(bins).values())
        mass = copies * prod(masses[t] for t in bins)
        for gate in range(m + 1, L + 2):
            rank = max((j for j in range(1, L + 1)
                        if counts[j] + m * (j >= gate) >= j), default=0)
            if rank:
                payoff[gate] += mass * counts[rank] / rank
    return payoff


def check():
    cases = differences = 0
    for n in range(1, 8):
        for m in range(1, 4):
            for L in range(m + 1, n + m + 1):
                masses = [0] + [Fraction(t*t + 1, 2*(L+5)**3) for t in range(1, L + 1)]
                masses.append(1 - sum(masses))
                assert masses[-1] > 0
                payoff = enumerate_payoffs(n, m, L, masses)
                p = [sum(masses[1:j+1]) for j in range(L + 1)]
                for gate in range(m + 1, L + 2):
                    p[0] = gate
                    assert scores(n, m, L, p) == payoff[gate]
                    cases += 1
                    if gate <= L:
                        actual = scores(n, m, L, p, gate - m)
                        assert actual == payoff[gate] - payoff[gate+1]
                        differences += 1
    print("PASS n=1..7 m=1..3 all cutoffs m<L<=n+m, one rational mass vector per cutoff")
    print("Exact matches:", cases, "gated payoffs and", differences, "successive differences")


if __name__ == "__main__":
    check()


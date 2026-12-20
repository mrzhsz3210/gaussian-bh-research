"""Seven tests, three centered Gaussian nulls, arbitrary alternatives.

A rational finite certificate. See three.md. This file uses the Python
standard library only and checks the exact numbers printed in the note.
"""

from fractions import Fraction as F
from itertools import product

# Pair correction in units of 1/840. The omitted row and column are zero.
D = [
    [-1680, -1008, -784, -567, -504, 0, 0],
    [-1008, 0, -210, -315, -252, 0, 0],
    [-784, -210, 0, -105, -56, 0, 0],
    [-567, -315, -105, 0, 0, 210, 0],
    [-504, -252, -56, 0, 0, 336, 36],
    [0, 0, 0, 210, 336, 840, 288],
    [0, 0, 0, 0, 36, 288, 504],
]

# Nonnegative weights on adjacent-row changes, in units of 1/15.
ROWS = [
    (1, 3, 11),
    (1, 6, 2),
    (1, 7, 11),
    (2, 3, 2),
    (2, 7, 22),
    (3, 6, 12),
    (3, 7, 12),
    (4, 5, 1),
    (4, 7, 23),
    (5, 7, 24),
    (6, 5, 2),
    (6, 7, 9),
]


def verify():
    def price(i, j):
        return D[i - 1][j - 1] if max(i, j) <= 7 else 0

    def g(i):
        return F(1, i) if i <= 5 else F(0)

    for values in product(range(1, 9), repeat=3):
        bound = sum(g(i) for i in values) + sum(
            F(price(values[i], values[i - 1]), 3 * 840) for i in range(3)
        )
        oracle = max(
            F(min(r, sum(v <= r for v in values)), r)
            if sum(v <= r for v in values) + 4 >= r
            else F(0)
            for r in range(1, 8)
        )
        assert bound >= oracle, values

    def change(i, j):
        return 56 * sum(
            w * (int(i == ell + 1) - int(i == ell)) for ell, end, w in ROWS if j <= end
        )

    assert all(1 <= ell <= 6 and 1 <= j <= 7 and w > 0 for ell, j, w in ROWS)
    for i, j in product(range(1, 8), repeat=2):
        assert price(i, j) == price(j, i)
        assert 2 * price(i, j) <= change(i, j) + change(j, i)
    a = 3 * sum(F(1, i) for i in range(1, 6))
    b = F(sum(max(0, x) for row in D for x in row), 840)
    assert (a, b) == (F(137, 20), F(257, 70))
    print("PASS 512 ordered null states, 49 symmetrized price comparisons")
    print("Upper bound divided by h:", a, "+", b, "* h")
    assert a + b * F(2, 49) < 7
    # Q(sqrt(2)-1)>2/7 follows already from sqrt(2)-1<1/2,
    # phi(0)<2/5 and 1/2-(1/2)*(2/5)=3/10>2/7.
    print("At q=1/20: FDR <=", (a + b * F(1, 140)) / 140)
    print("At q=2/7: FDR/q <=", (a + b * F(2, 49)) / 7)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    verify()

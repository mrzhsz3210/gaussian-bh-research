"""Check the two-truth finite rank calculation in six_boundary.md."""
from fractions import Fraction as F
from itertools import product


def g(x):
    return F((x <= 2) + (x <= 4), 2)


def payoff(x, y, a, b):
    p = sorted([x, y, a, b])
    r = max([0] + [k for k, v in enumerate(p, 1) if v <= k])
    return F((x <= r) + (y <= r), max(1, r))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    count = coarse = 0
    best = F(1)
    for x, y, a, b in product(range(1, 7), range(1, 8), range(1, 8), range(1, 5)):
        if abs(x - y) >= 2 or (x > 3 and a > 4):
            continue
        d = ((x <= 2) != (y <= 2)) + ((x <= 2) != (a > 4))
        loss = (g(x) + g(y)) / 2 - payoff(x, y, a, b)
        if d == 0:
            assert loss >= F(x <= 2 and b <= 3, 3)
            coarse += 1
        if 2 < x <= 4 and 2 < y <= 4 and a > 4 and b <= 3:
            continue
        assert loss >= F(d, 24)
        if d:
            best = min(best, loss / d)
        count += 1
    print("PASS", coarse, "coarse states,", count, "refined states, minimum loss per mismatch", best)

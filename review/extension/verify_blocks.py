"""Finite arithmetic for pages 16-20. The asymptotic estimates are analytic.
Check the group allocations, the one-group payoff inequalities and the complete
two-group overlap formula independently of the seven-dimensional calculations.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def root_lower(x, k):
    scale = 10**12
    lo, hi = 0, scale + 1
    while hi > lo + 1:
        p = (lo + hi) // 2
        if F(p, scale) ** k <= x:
            lo = p
        else:
            hi = p
    v = F(lo, scale)
    require(v**k <= x < F(hi, scale) ** k, "root")
    return v


def fee(d, k, m):
    if not k:
        return F(0)
    x = F(d, d + m)
    return d * k * (1 - (x if k == 1 else root_lower(x, k)))


def allocations():
    total = 0
    bounds = {
        (5, 3): F(14, 15),
        (5, 4): F(24, 25),
        (6, 3): F(7, 8),
        (6, 4): F(44, 45),
        (6, 5): F(35, 36),
    }
    exceptions = []
    for (K, n), bound in bounds.items():
        m = K - n
        rows = 0
        exact = False
        for g in range(1, n + 1):
            for d in combinations_with_replacement(range(1, n + 1), g):
                if sum(d) != n:
                    continue
                for w in product(range(m + 1), repeat=g):
                    if sum(w) != m:
                        continue
                    rows += 1
                    x = (n + sum(fee(i, j, m) for i, j in zip(d, w))) / K
                    if x == 1:
                        exceptions.append((K, n, d, w))
                        continue
                    require(x <= bound, (K, n, d, w, x, bound))
                    if x == bound and max(w) == 1:
                        exact = True
        require(exact, "upper bound not attained by a rational case")
        total += rows
        print("PASS group assignments", K, n, rows, "strict-case maximum", bound)
    require(total == 80 and exceptions == [(6, 4, (2, 2), (1, 1))], ("equality cases", exceptions))
    print("PASS all", total, "cases. Only tie:", exceptions[0])


def bh(u, v, a, b):
    nulls = [u, u, v, v]
    r = max([0] + [i for i, x in enumerate(sorted(nulls + [a, b]), 1) if x <= i])
    return F(sum(p <= r for p in nulls), max(r, 1))


def baseline(u):
    return F(u <= 2) + F(2 < u <= 4, 2)


def isolated():
    bins = range(1, 8)
    for u, a, b in product(bins, repeat=3):
        x = bh(u, 7, a, b) - baseline(u)
        neg = max(-x, 0)
        pos = max(x, 0)
        require(6 * pos == int(2 < u <= 3 and min(a, b) <= 3 and max(a, b) > 4), "M")
        require(neg >= F(u <= 2 and b <= 3, 3) + F(3 < u <= 4 and b > 4, 2), "N")
        if u <= 2 and a <= 4 and b <= 4:
            require(neg == F(1, 2), "early")
        if 2 < u <= 4 and a > 4:
            require(neg == F(1, 2) or pos == F(1, 6), "late")
    # As U increases the unassigned p value B is nondecreasing after freezing.
    # For each of four unit cells, allow A to choose separately at the sampled offset.
    # A uniform common offset in the cells suffices by linearity of integration.
    count = 0
    for b in combinations_with_replacement([3, 4, 7], 4):
        for a in product([3, 4, 7], repeat=4):
            diff = [bh(u, 7, v, w) - baseline(u) for u, (v, w) in enumerate(zip(a, b), 1)]
            require(3 * sum(max(x, 0) for x in diff) <= sum(max(-x, 0) for x in diff), "monotone")
            count += 1
    print("PASS 343 isolated states and", count, "ordered four-cell tests")


def correction():
    # Bin 7 denotes p>q. Maps use 1 (bin 7) below or at 2h and 4h otherwise.
    def alt(p):
        return 7 if p <= 2 else 4

    def G(u, v):
        a, b = alt(u), alt(v)
        return bh(u, v, a, b) - bh(u, 7, a, b) - bh(7, v, a, b)

    terms = defaultdict(F)
    for u, v in product(range(1, 7), repeat=2):
        terms[max(u, v), min(u, v)] += G(u, v) - G(u + 1, v) - G(u, v + 1) + G(u + 1, v + 1)
    terms = {k: v for k, v in terms.items() if v}
    expected = {
        (2, 2): F(-14, 15),
        (4, 2): F(1),
        (5, 2): F(-2, 5),
        (6, 2): F(-1, 3),
        (6, 4): F(-1),
        (6, 6): F(2, 3),
    }
    require(terms == expected, ("overlap", terms))
    for u, v in product(range(1, 8), repeat=2):
        val = F(0)
        for (i, j), coef in terms.items():
            # Split each merged off-diagonal coefficient between its two transposes.
            val += coef * F(int(u <= i and v <= j) + int(u <= j and v <= i), 2)
        require(val == G(u, v), ("cell", u, v, val, G(u, v)))
    at_zero = sum(c * F(i * j, 36) for (i, j), c in terms.items())
    require(at_zero == F(-14, 135), at_zero)
    print("PASS 49 overlap cells and all coefficients. Ratio at independence", at_zero)
    # The isolated terms hold the same alternatives fixed. Replacing the other
    # alternative too would change the total correction by C42-C22.
    raw = (
        sum(
            bh(u, v, alt(u), alt(v)) - baseline(u) - baseline(v)
            for u, v in product(range(1, 7), repeat=2)
        )
        / 36
    )
    require(raw == F(-29, 135) and at_zero - raw == F(1, 9), "isolated-vs-baseline")
    print("PASS two normalizations at independence: isolated", at_zero, "baseline", raw)
    # A p value above 4h can still cross at 5h or 6h in the two-block calculation.
    # The canonical replacement is an upper bound, not an exact pointwise identity.
    count = 0
    strict = 0
    for u, v in product(range(1, 7), repeat=2):
        for a in [5, 6, 7] if u <= 2 else [4]:
            for b in [5, 6, 7] if v <= 2 else [4]:
                actual = bh(u, v, a, b) - bh(u, 7, a, b) - bh(7, v, a, b)
                require(actual <= G(u, v), ("upper comparison", u, v, a, b))
                count += 1
                strict += int(actual < G(u, v))
    require(count == 100 and strict > 0, "upper check")
    print("PASS", count, "two-group comparisons including thresholds 5h, 6h;", strict, "strict.")
    # C22>=C42/2, C52>=C42, C62>=C42, C64>=2*C66/3, C42>=2*C66/9 for rho>=0.
    u = terms[2, 2] / 2 + terms[4, 2] + terms[5, 2] + terms[6, 2]
    require(u == F(-1, 5) and F(2, 3) * terms[6, 4] + terms[6, 6] == 0, "correction")
    print("PASS nonnegative-rho coefficient bound", u * F(2, 9))


if __name__ == "__main__":
    allocations()
    isolated()
    correction()

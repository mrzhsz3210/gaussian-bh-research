"""A common separation interval for all K>=8. See all-dimensions.md.

The bridge across dimensions uses rational arithmetic. The finite upper
through 1000 also needs one instance of the global orientation calculation.
"""

from fractions import Fraction as F
from itertools import pairwise, product
from math import comb, factorial

from flint import ctx

from global_bound import best, orientation, real

P = F(11, 12500)
REGULAR = P / 2


def records(k, c, w):
    j = 0
    while c**j < k:
        j += 1
    return c / (1 - w / 2) * (1 + P * c * (j + 1) / w)


def layer(r, n, m):
    assert r >= 2 and n >= m >= 1
    return sum(F(r, n + j * r) for j in range(1, m + 1))


def tailfactor(r, n, m):
    # Uniform lower bound. The actual exponent N-1 is at most r.
    return (1 - P) * (1 - P * F(n + m * r, r * (n + m))) ** r


def report(label, low, high):
    print(
        label,
        "mixed floor, all-null ceiling (1e-8)",
        low * 10**8 // 1,
        -((-high * 10**8) // 1),
    )
    assert low > high


def direct(k, r, n, m, b, q, clip):
    # A separate exact check using the actual sorted p-values.
    # Applicable here for small block systems only.
    h = q / k
    d = k - b * r * (m + n)
    assert n >= m and d >= 0
    a = [b * (n + j * r) for j in range(m + 1)]
    limit = a[-1] if clip else 0
    labels = [(s, k + 1, h) for s in range(1, k + 1)]
    labels.extend((k + 1, s, h) for s in range(1, limit + 1))
    labels.append((k + 1, k + 1, 1 - (k + limit) * h))
    filler = (
        ([(i, h) for i in range(1, k + 1)] + [(k + 1, 1 - q)]) if d else [(k + 1, F(1))]
    )

    def signal(s, v):
        return [min(v, (a[j] if s > a[j - 1] else k + 1)) for j in range(1, m + 1)] * b

    def bh(nulls, alts):
        return max([0] + [t for t, x in enumerate(sorted(nulls + alts), 1) if x <= t])

    total = F(0)
    count = 0
    for sample in product(labels, repeat=r):
        prob = F(1)
        nulls = []
        alts = []
        for v, u, w in sample:
            prob *= w
            nulls.extend([v] * (b * n))
            alts.extend(signal(v, u))
        for v, w in filler:
            true = nulls + [v] * d
            t = bh(true, alts)
            total += prob * w * F(sum(x <= t for x in true), max(1, t))
            count += 1
    gain = mass = event = F(0)
    for sample in product(labels, repeat=r - 1):
        prob = F(1)
        nulls = [0] * (b * n)
        alts = []
        for v, u, w in sample:
            prob *= w
            nulls.extend([v] * (b * n))
            alts.extend(signal(v, u))
        for v, w in filler:
            true = nulls + [v] * d
            ranks = [
                bh(true, alts + (a[1 : j + 1] + [k + 1] * (m - j)) * b)
                for j in range(m + 1)
            ]
            assert all(x >= y for x, y in zip(ranks, a))
            assert all(x <= y for x, y in pairwise(ranks))
            gain += (
                prob
                * w
                * sum(F(c, x) - F(c, y) for c, x, y in zip(a, ranks, ranks[1:]))
            )
            mass += prob * w
            # For a clipped construction the direct labels do not retain
            # the upper tail of the filler, so check the rank event without
            # imposing that additional harmless restriction.
            active = nulls[b * n :] + [v] * d
            if all(y > a[-1] + j for j, y in enumerate(sorted(active), 1)) and all(
                u > a[-1] for _, u, _ in sample
            ):
                assert ranks == a
                event += prob * w
    assert mass == 1 and (d + r * b * n * (1 + gain)) / k == total / q
    e = 1 + int(clip)
    exact = (1 - e * a[-1] * h) ** (r - 2 + int(d > 0)) * (1 - q - (e - 1) * a[-1] * h)
    assert event >= exact and gain >= exact * layer(r, n, m)
    return count


def small():
    ctx.prec = 112
    u = orientation(1000, P, 100, 160)
    W = best(1000, 1000, P, ctx.prec)
    assert u < F(89, 100000) and W < real(F(125, 10**6))
    low = (
        1 - F(1, 5) + F(4, 5) * (1 - F(4, 51)) * F(5, 7) * (1 - P) * (1 - F(204, 5) * P)
    )
    high = 1 + 999 * F(125, 10**6) * (1 + 998 * F(89, 100000))
    report("51..1000", low, high)


def medium():
    # r=floor(k/27) ranges over 37,...,370.
    B = (1 - P) * (1 - F(20 + 7 * 370, 27) * P)
    low = F(975, 1001) * F(20, 27) * (1 + B * layer(37, 20, 7))
    report("1001..9999", low, records(10**4, F(23, 20), F(3, 10)))
    for r, n, m, start, end, c, w in [
        (30, 20, 7, 10**4, 10**6, F(6, 5), F(7, 20)),
        (200, 100, 40, 10**6, 10**20, F(5, 4), F(1, 2)),
    ]:
        D = r * (n + m)
        low = (
            (1 - F(D, start)) * F(n, n + m) * (1 + tailfactor(r, n, m) * layer(r, n, m))
        )
        report(str(start) + ".." + str(end - 1), low, records(end, c, w))


def loglower(x):
    assert x > 1
    v = (x - 1) / (x + 1)
    return 2 * sum(v**i / i for i in range(1, 23, 2))


def huge():
    r, n, m = 10**6, 10**9, 211000
    D = r * (n + m)
    assert n + m * r == 212 * n
    p = P * 212 / r
    assert 0 < p * r < 1
    prob = (1 - P) * sum((-p) ** i * comb(r, i) for i in range(8))
    ratio = F(n + (m + 1) * r, n + r)
    integral = 7 * loglower(F(2)) + loglower(ratio / 128)
    low = (1 - F(D, 10**20)) * F(n, n + m) * (1 + prob * integral)
    # The exponential series after 1/9! has ratios <=1/10.
    e_upper = sum(F(1, factorial(i)) for i in range(9)) + F(10, 9 * factorial(9))
    assert 2 * e_upper < F(5437, 1000)
    report(">= 10^20", low, F(5437, 1000))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    cases = [
        (8, 2, 2, 2, 1),
        (10, 2, 3, 2, 1),
        (11, 2, 3, 2, 1),
        (12, 3, 2, 2, 1),
        (14, 2, 4, 3, 1),
        (16, 2, 2, 2, 2),
        (18, 2, 2, 2, 2),
    ]
    count = sum(direct(*row, F(1, 20), clip) for row in cases for clip in (False, True))
    print("PASS direct multilevel comparisons,", count, "sorted cells")
    small()
    medium()
    huge()
    print("PASS bridge K >= 51 for q <=", P, "and with clipping for q <=", REGULAR)

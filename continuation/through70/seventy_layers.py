"""Lower certificates at every 0 < q <= 1/20 with a partial last layer.

Run from the directory containing global_bound.py. The equicorrelated
groups here have negative correlations. No clipping is imposed.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb

from flint import arb

from global_bound import ceil, quantile, real


# The complete layers have r entries, and only u have a last signal.
def parameters(k):
    r, n = (
        (6, 6)
        if k <= 54
        else (7, 6)
        if k <= 59
        else (6, 7)
        if k == 60
        else (7, 6)
        if k <= 62
        else (7, 7)
        if k == 63
        else (8, 6)
        if k <= 66
        else (7, 7)
    )
    m, u = divmod(k - r * n - 1, r)
    return r, n, m, u + 1


def end_ranks(r, n, m, u, has_last):
    """Ends of the intervals determining the representative's target."""
    assert r >= 3 and 1 <= u <= r and 1 <= m < n
    return [n + j * r for j in range(m + int(has_last))] + [n + m * r + u]


def lower(k, fine):
    assert 51 <= k <= 70
    r, n, m, u = parameters(k)
    assert k == r * (n + m) + u
    h = F(1, 20 * k)
    rho = arb(1) / (r - 1)
    den = (1 - rho * rho).sqrt()
    panels = 32 if fine else 16

    @lru_cache(None)
    def x(b):
        return quantile(h * b)

    value = arb(0)
    for last, count in [(False, r - u), (True, u)]:
        if not count:
            continue
        ends = end_ranks(r, n, m, u, last)
        cur = arb(0)
        prev = 0
        for j, b in enumerate(ends):
            missing = len(ends) - 1 - j
            for v in range(1, panels + 1):
                y = x(F(prev) + F(v * (b - prev), panels))
                loss = arb(0)
                for ell in range(1, r):
                    rank = ends[-1] + ell * n - missing
                    assert b < rank <= k
                    cut = (x(rank) + rho * y) / den
                    prob = (cut / arb(2).sqrt()).erfc() / 2
                    loss += comb(r - 1, ell) * prob**ell * real(F(rank - b, rank))
                assert loss < 1
                cur += real(F(b - prev, panels * b)) * (1 - loss)
            prev = b
        value += count * cur
    return -ceil(-n * value / k, 10**9), r, n, m, u


def check_ranks():
    """Sort the actual p-value bins, including intervening and surplus ranks."""
    total = 0
    for r in [3, 4, 5]:
        for m in (1, 2, 3):
            for n in (m + 1, m + 2):
                for u in range(1, r + 1):
                    k = r * (n + m) + u
                    a = [n + j * r for j in range(m + 1)] + [n + m * r + u]
                    selected = r <= 4 or (m == 2 and u in (1, r))
                    if not selected:
                        continue
                    # Test thresholds, the next bins, and selected outer ranks.
                    tiers = [a[j + 1] for j in range(m + 1)]
                    grid = sorted(
                        {
                            1,
                            *[z + off for z in a for off in (0, 1)],
                            a[-1] + n,
                            k,
                            k + 1,
                        }
                    )
                    for bins in product(grid, repeat=r):
                        p = []
                        for i, b in enumerate(bins):
                            p.extend([b] * n)
                            p.extend(
                                tiers[j] if b > a[j] else k + 1
                                for j in range(m + int(i < u))
                            )
                        assert len(p) == k
                        R = max(
                            (j for j, v in enumerate(sorted(p), 1) if v <= j), default=0
                        )
                        others = sum(z <= R for z in bins) - 1
                        for i, v in enumerate(bins):
                            if v > a[-1]:
                                continue
                            ends = end_ranks(r, n, m, u, i < u)
                            b = next(y for y in ends if y >= v)
                            miss = len(ends) - 1 - ends.index(b)
                            assert R >= b and others >= 0
                            assert (
                                R == b
                                if others == 0
                                else R <= a[-1] + n * others - miss
                            )
                        total += 1
    print("PASS direct partial-layer sorting", total)

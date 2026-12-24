"""Independent repeated tests under clipping, or a negative simplex without clipping."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb

from flint import arb
from global_bound import ceil, quantile, real, tail
from seventy_layers import end_ranks
from tier_exact import exact

P = F(1, 20)
H = F(9, 200)


def parameter(k):
    if k < 63:
        return 7, 6
    if k == 63:
        return 7, 7
    if k <= 66:
        return 8, 6
    if k <= 71:
        return 7, 7
    if k == 72:
        return 9, 6
    if k <= 75:
        return 8, 7
    if k <= 78:
        return 7, 8
    if k <= 81:
        return 8, 7
    if k <= 83:
        return 9, 7
    if k == 84:
        return 7, 9
    raise ValueError(k)


def lower(k, fine, r=None, n=None, q=P, add=True):
    if r is None:
        r, n = parameter(k)
    m, u = divmod(k - n * r - 1, r)
    u += 1
    assert r >= 3 and n >= m + 1 and 1 <= u <= r and m >= 0 and r * (n + m) + u == k
    panels = 64 if fine else 32
    rho = arb(1) / (r - 1)
    den = (1 - rho * rho).sqrt()

    @lru_cache(None)
    def x(y, p=q):
        return quantile(p * y / k)

    def conditional(y, c, p=q):
        return tail((x(c, p) + rho * x(y, p)) / den)

    val = arb(0)
    B = n + m * r + u
    for high, count in [(False, r - u), (True, u)]:
        if count == 0:
            continue
        endpoints = end_ranks(r, n, m, u, high)
        a = 0
        for j, b in enumerate(endpoints):
            miss = len(endpoints) - 1 - j
            loss = arb(0)
            for idx in range(1, panels + 1):
                y = a + F(idx * (b - a), panels)
                for ell in range(1, r):
                    c = B + ell * n - miss
                    assert 1 <= b < c <= k
                    loss += (
                        comb(r - 1, ell) * conditional(y, c) ** ell * real(F(c - b, c))
                    )
            assert loss < panels
            val += count * real(F(b - a, b)) * (1 - loss / panels)
            a = b
    # Extra contribution when group i falls just above the last layer,
    # and only one other group j has any chance of appearing.
    extra = arb(0)
    if add:
        top = B + n
        for j, long_count in [(False, r - u), (True, u)]:
            if long_count == 0:
                continue
            ends = end_ranks(r, n, m, u, j)
            start = top - len(ends) + 1
            assert B <= start
            minimum = conditional(B, start, H)
            term = minimum * (start - B)
            for ell, c in enumerate(range(start + 1, top + 1)):
                earlier = ends[ell]
                prob = conditional(B, c, H) - conditional(c, earlier, q)
                term += prob.max(0)
            extra += long_count * (r - 1) * term / top
        extra *= 1 - real(q) * (r - 2)
    return [-ceil(-x * n / k, 10**9) for x in (val, extra, val + extra)]


def clipped(k):
    assert 61 <= k <= 73
    if k <= 69:
        r, n = parameter(k)
    elif k == 70:
        r, n = 7, 8
    else:
        r, n = 8, 7
    p = min(exact(k, r, n))
    return int(p * 10**9 // 1), r, n

"""Isolated-rank bound for 7 tests with nonpositive null correlations.

See nonpositive.md. FLINT supplies rigorous univariate enclosures.
NumPy is used for bounded signed 64-bit integer arrays only.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise

import numpy as np
from flint import arb, ctx

from global_bound import ceil, density, quantile, real, tail
from jumps import overlaps, path_checks

S = 10**9
H = F(1, 140)
OFFSET = F(2071, 20000)
SLOPE = F(9, 20)


@lru_cache(None)
def z(i):
    return quantile(i * H)


def concentration(m, N, L):
    """Upper function at x^2 in each interval [i/N,(i+1)/N].
    Integrate in the height of the charge on L equal steps per unit.
    """
    assert L % 12 == 0
    top = m * L // (m + 1)
    sizes = []
    for j in range(1, top):
        y = F(j, L)
        width = sum(
            (
                z(y * r / (r - 1)) - z(r * (1 - y))
                for r in range(2, m + 2)
                if y < F(r - 1, r)
            ),
            arb(0),
        )
        assert width > 0
        sizes.append(width)
    root = 2 * arb(2).sqrt()
    out = []
    for i in range(N - 1):
        beta = (arb(i + 1) / (N - i - 1)).sqrt() / root
        total = 1 + sum((beta * u).erf() for u in sizes)
        out.append(ceil(total / L, S))
    out.extend([ceil(real(F(m, m + 1)), S)] * 2)
    assert max(out) <= S and min(out) > 0
    return out


def budget(m, N, L):
    n = 7 - m
    a = np.array(concentration(m, N, L), dtype=np.int64)
    # At most 6 terms, each bounded by S.
    dp = np.zeros(N + 1, dtype=np.int64)
    for _ in range(n - 1):
        dp = np.array(
            [np.max(a[: i + 1] + dp[i::-1]) for i in range(N + 1)], dtype=np.int64
        )
    lower = 81 * N // 100 if m == 3 else 0
    v = max(int(a[i]) + int(dp[N - i]) for i in range(lower, N + 1))
    print(
        "m =",
        m,
        "height panels per unit",
        L,
        "budget",
        N,
        "min index",
        lower,
        "upper in 1e-9",
        v,
    )
    assert v < {1: 550000000, 2: 720000000, 3: 864200000}[m]
    return F(v, S)


def short_interval():
    # Bound sum of the areas of the three individual profiles.
    def lam(j):
        return density(z(j)) / real(j * H)

    bound = density(arb(0)) * sum(lam(1) - lam(j) for j in (2, 3, 4))
    assert bound < real(F(444, 1000))
    # Compare on 0<=x<=.3 using 1/sqrt(1-x^2)<=1/sqrt(.91).
    assert F(444, 1000) ** 2 < F(466, 1000) ** 2 * F(91, 100)
    assert 2 * SLOPE * F(3, 10) < F(466, 1000)
    assert SLOPE * F(3, 10) ** 2 + OFFSET > F(466, 1000) * F(3, 10)
    print("Small x slope", bound.str(8), "and affine majorant verified")


def hats(step):
    """Upper weights of linear interpolation on [-5,5]."""
    L = 10 * step
    weights = [arb(0) for _ in range(L + 1)]
    for i in range(L):
        x = arb(i - 5 * step) / step
        y = x + arb(1) / step
        p = tail(x) - tail(y)
        w = (density(x) - density(y) - x * p) * step
        assert 0 < w < p
        weights[i] += p - w
        weights[i + 1] += w
    out = [ceil(w, S) for w in weights]
    assert min(out) >= 0 and sum(out) < S + 2 * len(out)
    assert (sum(out) * S) * 2 < 2**63
    return np.array(out, dtype=np.int64)


def integer_chain(weights, profiles):
    """Three consecutive runs in the order 4,3,2. Empty runs allowed.
    Rows are translations and columns are the residual quadrature nodes.
    Each path has at most one charge per node and is bounded by S*sum(weights).
    """
    count = len(weights)
    prev = np.zeros(count + 1, dtype=np.int64)
    for profile in profiles:
        assert len(profile) == 2 * count - 1 and min(profile) >= 0 and max(profile) <= S
        samples = np.lib.stride_tricks.sliding_window_view(
            np.asarray(profile, dtype=np.int64), count
        )
        new = prev.copy()
        for start in range(0, count, 96):
            rows = samples[start : start + 96]
            prefix = np.empty((len(rows), count + 1), dtype=np.int64)
            prefix[:, 0] = 0
            np.cumsum(rows * weights, axis=1, dtype=np.int64, out=prefix[:, 1:])
            best = np.maximum.accumulate(prev - prefix, axis=1)
            new = np.maximum(new, np.max(prefix + best, axis=0))
        prev = new
    return int(prev[-1])


def mesh_bound(x, step, weights, size=1):
    # x is a rational positive upper endpoint of a correlation interval.
    beta = real(x) / (1 - real(x) ** 2).sqrt()
    scale = 1 / (beta * step)
    radius = 10 * step
    # Divide the group charge by its multiplicity before applying
    # integer_chain. At size=2 the three ranks are 5,4,3.
    assert size in (1, 2)
    centre = z(size)
    mass = real(H * size)
    assert z(size + 3) > 0 and density(centre) / mass < real(F(14, 5))
    profiles = [[] for _ in range(3)]
    for i in range(-radius, radius + 1):
        u = tail(centre + i * scale) / mass
        for row, j in zip(profiles, range(size + 3, size, -1), strict=True):
            # The sign of i fixes which affine branch applies.
            if i < 0:
                v = (1 - size * u / j).max(arb(0))
            else:
                v = (j - size) * u / j
            row.append(ceil(v, S))
    peak = integer_chain(weights, profiles)
    # Two interpolation errors. Negative curvature mass per function
    # is at most 2*lambda_size/beta. Each error has factor phi(0)/(8 step^2).
    err = 12 * density(arb(0)) * density(centre) / (mass * beta * 8 * step**2)
    return size * (F(peak, S * S) + F(ceil(err + 2 * tail(arb(5)), S), S))


def moderate(step):
    weights = hats(step)
    used = {}
    todo = [(F(3, 10), F(9, 10))]
    accepted = []
    while todo:
        a, b = todo.pop()
        if b not in used:
            used[b] = mesh_bound(b, step, weights)
        slack = OFFSET + SLOPE * a * a - used[b]
        if slack > 0:
            accepted.append((a, b, slack))
        else:
            assert b - a > F(1, 10**6), (a, b, float(slack), float(used[b]))
            c = (a + b) / 2
            todo.extend([(a, c), (c, b)])
    intervals = sorted(accepted)
    assert intervals[0][0] == F(3, 10) and intervals[-1][1] == F(9, 10)
    assert all(i[1] == j[0] for i, j in pairwise(intervals))
    print(
        "m = 3, moderate x, step 1 /",
        step,
        "intervals",
        len(accepted),
        "minimum slack in 1e-12",
        min(z for x, y, z in accepted) * 10**12 // 1,
    )


def check(fine):
    ctx.prec = 160 if fine else 100
    print("Arb bits", ctx.prec)
    path_checks()
    N, L, step = (2000, 360, 125) if fine else (1000, 240, 100)
    costs = {m: budget(m, N, L) for m in (1, 2, 3)}
    short_interval()
    moderate(step)
    costs[3] = max(costs[3], 4 * OFFSET + SLOPE)
    for m in (1, 2, 3):
        n = 7 - m
        final = n + m * costs[m] + overlaps(n)
        assert final < 7
        print(
            "n =",
            n,
            "FDR / h (upper)",
            final,
            "FDR / q ceiling in 1e-9",
            -((-final * 10**9) // 7),
        )
    print("PASS nonpositive null correlations for every 0 < q <= 1/20")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))

"""Angular cell bounds and simultaneous Gaussian shifts for separated.py.

For weights (1,1,2) or (1,2,2) check every pair of cells, using a
symmetric residual-budget test for the third.  For four singletons the
remaining case admits a single favorable direction.  See separated.md.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise

import numpy as np
from flint import arb

from costgrid import UNIT, S, tabulate, z
from global_bound import density, real, tail
from nonpositive import OFFSET, SLOPE, hats, mesh_bound
from seven_upper import ceil
from two_groups import prices

E = F(1, 100)
Q = 10**12


@lru_cache(None)
def profile(x, fine):
    return mesh_bound(x, 80 if fine else 60, residual_weights(fine))


@lru_cache(None)
def residual_weights(fine):
    return hats(80 if fine else 60)


def four(fine):
    # Each column either has an extreme entry, omits an entry, is
    # short in l1, or participates in the joint shift at one row.
    def mills(j):
        return density(z(j)) * 140 / j

    c = density(arb(0))
    assert c * sum(mills(1) - mills(t) for t in (2, 3, 4)) < arb(442) / 1000
    assert c * (mills(1) - mills(4)) < arb(196) / 1000
    top = 4 * OFFSET + SLOPE * (1 + 3 * E)
    missing = top - OFFSET
    # On x<=.3 short_interval gives .466x; then use an affine chord.
    for x in [F(3, 10), F(9, 10)]:
        assert OFFSET + SLOPE * x * x < F(53, 100) * x
    short = F(53, 100)
    div = 2 if fine else 1
    grid = [F(j, 1000 * div) for j in range(900 * div, 970 * div, 2)]
    grid += [F(j, 1000 * div) for j in range(970 * div, 1000 * div + 1)]
    extreme = F(0)
    e = real(E)
    for l, u in pairwise(grid):
        y = (arb(3).sqrt() * e + ((1 + 2 * e) * (1 - real(l) ** 2)).sqrt()) ** 2
        assert y < arb(1) / 4
        extra = arb(442) / 1000 * (3 * y / (1 - y / 3)).sqrt()
        solo = profile(u, fine) if u < 1 else F(3, 4)
        extreme = max(extreme, solo + F(ceil(extra * S), S))
    assert max(missing, short, extreme) < top
    # Minimize the saving over t=max_j x_ij, splitting at t=1/2.
    coeff = arb(196) / 1000 * (3 * (1 + 2 * e)).sqrt()
    assert coeff > real(2 * SLOPE * F(4, 27))
    saving = 3 * OFFSET + SLOPE / 4 - F(ceil(coeff * S / (1 - 3 * e)), S)
    high = max(extreme, missing, short) + 2 * top
    shift = 3 * top - saving
    print(
        "four: grid",
        len(grid) - 1,
        "extreme",
        float(extreme),
        "high",
        float(high),
        "joint",
        float(shift),
    )
    return max(high, shift)


def y(i, n):
    return F(i * i, i * i + (n - i) ** 2)


@lru_cache(None)
def angular(n):
    def floor(v):
        return v.numerator // v.denominator

    div = 2 * arb(2).sqrt()
    scales = np.array(
        [ceil(arb(i) * UNIT / ((n - i) * div)) for i in range(1, n)], dtype=np.int64
    )
    Y = np.array([floor(y(i, n) * Q) for i in range(n)], dtype=np.int64)
    assert Y[0] == 0 and np.all(Y[1:] > Y[:-1])
    e = real(E)
    rest = []
    for i in range(n):
        u = arb(int(Y[i])) / Q
        a = (arb(2).sqrt() * e + ((1 + e) * (1 - u)).sqrt()) ** 2
        rest.append(min(floor((1 + 2 * E) * Q) - int(Y[i]), ceil(a * Q)))
    assert min(rest) > 0 and max(rest) < 2 * Q
    return scales, Y, np.array(rest, dtype=np.int64)


def pair_max(b, c, symmetric=True):
    n = len(b)
    _, Y, rest = angular(n)
    assert len(c) == n and (not symmetric or np.array_equal(b, c))
    assert min(b) >= 0 and max(b) <= 2 * S and min(c) >= 0 and max(c) <= 2 * S
    assert np.all(c[1:] >= c[:-1])
    ans = []
    for start in range(0, n, 96):
        # For each of the first two squared projections, apply the
        # budget to the other two.  Round the projection down, the
        # remaining budget up, and evaluate the cost at a right endpoint.
        a = slice(start, start + 96)
        rem = np.minimum(rest[a, None] - Y[None, :], rest[None, :] - Y[a, None])
        if symmetric:
            rem = np.minimum(rem, Y[None, :])
        p = np.searchsorted(Y, rem, side="right") - 1
        val = np.max(np.where(p >= 0, b[None, :] + c[p], -1), axis=1)
        assert min(val) >= 0
        ans.extend(val)
    return np.array(ans, dtype=np.int64)


def triples(fine):
    n, L = (4800, 3600) if fine else (3200, 2400)
    scales, _, _ = angular(n)
    a = tabulate(1, 3, L, scales, 1)
    # Both the affine and additional translation bounds hold on the
    # indicated domain. The endpoint of each profile interval is used.
    knots = [F(i, 200) for i in range(60, 181)]
    prices_at = [-((-profile(v, fine) * S) // 1) for v in knots]
    j = 0
    for i in range(n):
        v = y(i + 1, n)
        if v > F(81, 100):
            break
        while knots[j] ** 2 < v:
            j += 1
        a[i] = min(a[i], -((-(OFFSET + SLOPE * v) * S) // 1), prices_at[j])
    assert np.all(a[1:] >= a[:-1])
    B = pair_max(a, a)
    A = tabulate(2, 3, L, scales, 1)
    # A second mesh for the normalized group charge b_{2,r}/2.
    step = 80 if fine else 60
    knots2 = [F(j, 120) for j in range(48, 117)]
    j = 0
    for knot in knots2:
        cost = mesh_bound(knot, step, residual_weights(fine), size=2)
        while j < n and y(j + 1, n) <= knot**2:
            A[j] = min(A[j], -((-cost * S) // 1))
            j += 1
    assert np.all((0 <= A) & (A <= 2 * S))
    price = prices()[(2, 3)]
    assert len(price) == 1 and price[0][0] == F(6, 5)
    rate = price[0][1] / 2
    cap = F(11, 30)
    penalty = [min(cap, rate * F(i, n - i)) for i in range(1, n)] + [cap]
    P = np.array([-((-u * S) // 1) for u in penalty], dtype=np.int64)
    # Large singleton loadings with a late rank-4 cut have cost <= .30.
    pivot = next(i for i in range(n) if y(i + 1, n) >= F(95, 100) ** 2)
    low = next(i for i in range(n) if y(i + 1, n) >= F(1, 100))
    t = arb(95) / 100
    assert t * z(3) > arb(3) / 2
    assert tail((t * z(3) - arb(3) / 2) / (1 - t * t).sqrt()) < arb(1) / 10
    assert a[pivot] >= 3 * S // 10
    limited = np.minimum(a, a[pivot])
    B0 = pair_max(limited, limited)
    B0[low:] = B[low:]
    assert np.all(B0 <= B)
    # If both remaining signals have early rank-4 cuts and very small
    # loadings on the doublet, they jointly force a loss in its first bins.
    assert (1 - 70 * tail(arb(5))) * (1 - 2 * tail(arb(1))) > arb(68) / 100
    joint = F(47, 30) - F(68, 100) + F(int(max(B[pivot:])) + 2 * int(max(B[:low])), S)
    result = np.full(n, 10**14, dtype=np.int64)
    M = 1000
    assert 30 * M * S < 10**14 < 2**60
    for w in range(M + 1):
        other = M * B + w * A + (M - w) * P
        normal = np.maximum.accumulate(other)
        cap_one = np.maximum.accumulate(M * B0 + w * A + (M - w) * P)
        cap_one[:pivot] = normal[:pivot]
        opt = M * B + w * A + (M - w) * (6 * S // 5) + normal + cap_one
        result = np.minimum(result, opt)
    upper = max(joint, F(int(max(result)), M * S))
    print("rank four gate: small", low, "large", pivot, "both pass bound", float(joint))
    assert upper < F(271, 100)
    print(
        "triple: cells",
        n * n,
        "height",
        L,
        "peak index",
        int(np.argmax(result)),
        "cost",
        float(upper),
    )
    return upper


def doublets(fine):
    n, L = (2400, 1800) if fine else (1600, 1200)
    scales, _, _ = angular(n)
    a = tabulate(1, 2, L, scales, 1)
    b = tabulate(2, 2, L, scales, 1)
    pivot = next(i for i in range(n) if y(i + 1, n) >= F(94, 100))
    cap = np.minimum(b, b[pivot])
    allsig = F(int(max(a + pair_max(b, b))), S)
    weak = F(int(max(a + pair_max(cap, cap))), S)
    add = F(int(max(pair_max(a, b, False)[pivot:])), S)
    print(
        "doublets: cells",
        n * n,
        "height",
        L,
        "costs",
        *[float(x) for x in (allsig, weak, add)],
    )
    return allsig, weak, add

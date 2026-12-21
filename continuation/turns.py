"""Seven tests, two doublets and a singleton with nonpositive correlations.

Integer inequalities, height integrals, angle bounds, and rectangular
interval verification of the two-variable rotation cost. See turns.md.
"""

import sys
from fractions import Fraction as F
from itertools import pairwise, product

import numpy as np
from flint import arb, ctx

from costgrid import S, dual, fees, z
from global_bound import real
from seven_finite import BIN, adjustment, fdp
from seven_upper import Bank, cdf, ceil, diffs

H = F(1, 140)
UNIT = 420


def curve(bank, table, eps=F(0), positive_only=False):
    coef = diffs(table)
    assert all(j < 8 for i, j in coef)
    err = bank.error * sum(abs(w) for w in coef.values()) / UNIT
    cols = [(w, bank.rectangle(i, j)) for (i, j), w in coef.items()]
    start = (
        bank.m // 2
        if not eps
        else bank.m - ceil((-real(eps)).acos() / arb.pi() * bank.m)
    )
    stop = bank.m // 2 if positive_only else bank.m
    val = max(sum(w * u[t] for w, u in cols) for t in range(start, stop + 1))
    return F(val, bank.unit * UNIT) + err


def cap(i, j, k, a, b):
    # The two 2/5 terms are applied separately for each orientation.
    gate = j == 8 and k > 5
    v = (168 * (i == 3) - 84 * (i <= 2)) * (gate and b <= 3)
    if i <= 2 and a <= 4 and gate:
        v -= 126
    if i in (3, 4) and a > 4:
        v += (-98 if i == 3 else -210) if gate else 84
    if i > 4 and a > 4 and (j <= 7 or k == 1):
        v += 168
    return v


def solo(i, s, a, b):
    t = max(k for k in range(s, s + 3) if s + (a <= k) + (b <= k) >= k)
    return UNIT * s // t if i <= t else 0


def finite(bank, eps=F(0), inflate=F(1)):
    ref = np.zeros((8, 8, 8), dtype=np.int64)
    over = ref.copy()
    for i, j, k in product(BIN, repeat=3):
        f = fdp(i, j, k, 8 if i <= 2 else 4, 8 if j <= 2 else 4)
        f += 280 * (5 < i <= 7 and 5 < j <= 7 and k == 1)
        baseline = 210 * sum(int(x <= 2) + int(x <= 4) for x in (i, j)) + 420 * (k == 1)
        ref[i - 1, j - 1, k - 1] = f - baseline
        best = -3 * UNIT
        for a, b in product(BIN, repeat=2):
            actual = fdp(i, j, k, a, b)
            v = f + adjustment(i, j, k, a, b) + cap(i, j, k, a, b) + cap(j, i, k, b, a)
            assert actual <= v, (i, j, k, a, b, v - actual)
            diff = actual - solo(i, 2, a, b) - solo(j, 2, a, b) - solo(k, 1, a, b)
            best = max(best, diff)
        over[i - 1, j - 1, k - 1] = best

    totals = []
    for name, A in [("isolated", over), ("reference", ref)]:
        assert np.all(A[:, -1, -1] == 0) and np.all(A[-1, :, -1] == 0)
        assert np.all(A[-1, -1, :] == 0)
        p = A[:, :, -1].copy()
        v = A[:, -1, :].copy()
        assert np.array_equal(A[-1, :, :], v)
        if name == "isolated" and not eps:
            p = p.clip(min=0)
            v = v.clip(min=0)
            pair = F(int(p.sum() + 2 * v.sum()), UNIT * 140)
        else:
            pair = curve(bank, p.tolist(), eps) + 2 * curve(bank, v.tolist(), eps)
        extra = (A - p[:, :, None] - v[:, None, :] - v[None, :, :]).clip(min=0)
        assert (
            np.all(extra[:, :, -1] == 0)
            and np.all(extra[:, -1, :] == 0)
            and np.all(extra[-1, :, :] == 0)
        )
        trip = F(int(extra.sum()), UNIT * 140**2) * inflate
        print(name, "pair and triple upper / h", float(pair), float(trip))
        totals.append(pair + trip)
        if name == "reference" and eps:
            a, b = p.tolist(), v.tolist()
            x, y = curve(bank, a, eps), curve(bank, b, eps)
            xx, yy = curve(bank, a, eps, True), curve(bank, b, eps, True)
            positive = max(xx + 2 * y, x + y + yy) + trip
            print("reference with a positive edge", float(positive))
            totals.append(positive)
    print("two oriented inequalities and overlaps checked on", 8**5, "states")
    return totals


def charge(s, t, r):
    return min(t, s) - min(F(t * s, r), s)


def mixed():
    # One increasing and one decreasing passing pattern, group weight two.
    s = 2
    vertices = {F(s * (r - k), r) for r in (3, 4) for k in range(s, r + 1)}
    assert vertices == {F(0), F(1, 2), F(2, 3), F(1)}
    for cost in sorted(vertices):
        nodes = set(map(F, range(5)))
        for r in (3, 4):
            if cost <= F(s * (r - s), r):
                nodes.update((cost * r / (r - s), r * (1 - cost / s)))
        pts = sorted(nodes)
        states = list(product(range(3), repeat=2))
        dp = {p: F(0) for p in states}
        for t, u in pairwise(pts):
            for i, j in states:
                if i and charge(s, t, 5 - i) <= cost:
                    dp[i, j] = max(dp[i, j], dp[i - 1, j])
                if j:
                    dp[i, j] = max(dp[i, j], dp[i, j - 1])
            for i, j in states:
                r = 4 if i >= 1 and j < 2 else 3 if i == 2 or j == 0 else 2
                if u <= r:
                    dp[i, j] += (u - t) * F(s, r)
        assert max(dp.values()) <= s + cost
    print("doublet mixed path vertices", len(vertices))


def budgets(fine):
    N, L = (5000, 600) if fine else (4000, 480)
    a = fees(1, 2, N, L)
    b = fees(2, 2, N, L)
    top = N * 94 // 100
    lim = np.minimum(b, b[top - 1])
    allsig = F(int(dual(dual(b, b), a)[-1]), S)
    small = F(int(dual(dual(lim, lim), a)[-1]), S)
    rest = F(int(dual(a, b)[N - top]), S)
    print("power panels", N, "height panels", L)
    print("costs all, both capped, two small terms", allsig, small, rest)
    assert rest < F(11, 100)
    return allsig, small, rest


def late():
    # A triangular charge beyond t=2 is at most 1 - (t-2)/2.
    # Bound 1/2 int_2^4 P(missing the 4 gate | X=z_t) dt from below.
    levels = [F(0), F(8, 100), F(13, 100), F(254, 1000)]
    assert z(F(5, 2)) > 2 and z(3) > 2 > z(4)
    ans = F(1)
    for l, r in pairwise(levels):
        lower = (cdf((z(F(5, 2)) - 2) / real(r)) + cdf((z(3) - 2) / real(r))) / 2
        if l:
            lower += cdf((z(4) - 2) / real(l))
        ans = min(ans, F(-ceil(-lower * S), S))
    print("late integral lower", ans)
    assert ans > F(3, 4)
    return 1 - ans / 2


# Integer scales for z, p, and the standard normal CDF lookup.
ZUNIT = 10**7
PUNIT = 140 * 10**6


def boxes(fine, positive=False):
    N = 2048 if fine else 1024
    L = 2048 if fine else 1024
    limit = 8 * L
    # If the index lies beyond either end, extend the bound to zero
    # or one in the appropriate direction.
    top = np.array(
        [ceil(cdf(arb(i) / L) * PUNIT) for i in range(-limit, limit + 1)] + [PUNIT],
        dtype=np.int64,
    )
    low = PUNIT - top[::-1]
    positions = list(range(7 * N)) + list(range(7 * N, 21 * N, 8)) + [21 * N]
    q = np.array(
        [10 * ZUNIT] + [ceil(z(F(u, N)) * ZUNIT) for u in positions[1:]], dtype=np.int64
    )
    assert q[1] < 5 * ZUNIT and q[-1] > 0
    assert (q[:-1] >= q[1:]).all()

    # positive s=alpha*ZUNIT or zero. At a=0 the ratio is understood
    # by monotonic limits; any exact threshold ties are covered.
    def bound(x, w, a, b, is_upper):
        y = (x - w) * L
        den = np.where(y >= 0, a if is_upper else b, b if is_upper else a)
        if is_upper:
            idx = -((-y) // np.maximum(1, den))
            idx = np.where(den == 0, np.where(y < 0, -limit, limit + 1), idx)
            return top[np.clip(idx + limit, 0, 2 * limit + 1)]
        idx = y // np.maximum(1, den)
        idx = np.where(den == 0, np.where(y > 0, limit, -limit - 1), idx)
        return low[np.clip(idx + limit + 1, 0, 2 * limit + 1)]

    den = 60 * PUNIT * N
    cap = 96 * (PUNIT // 1000) if positive else 12 * (PUNIT // 140)
    late_cap = 65 * (PUNIT // 1000) if positive else 8 * (PUNIT // 140)

    def area(a, b, u, v):
        # p(t) decreases with t. For bins 3 & 4 the concave
        # two-line majorant is largest at the clipped vertex.
        hi = bound(q, u, a, b, True)
        lo = bound(q[2 * N + 1 : 4 * N + 1] - 1, v, a, b, False)
        hi[0] = PUNIT
        s = -18 * int(np.maximum(PUNIT - cap - hi[: 2 * N], 0).sum())
        peak = np.maximum(lo, np.minimum(cap, hi[2 * N : 4 * N]))
        s += int((26 * np.minimum(peak[:N], cap) - 14 * peak[:N]).sum())
        s += int((42 * np.minimum(peak[N:], cap) - 30 * peak[N:]).sum())
        s += 24 * int(np.minimum(late_cap, hi[4 * N : 7 * N]).sum())
        s += 24 * (8 * int(hi[7 * N : -1].sum()) + 119 * N * int(hi[-1]))
        return F(s, den) + F(317 * b, 1000 * ZUNIT)

    todo = [(0, 254 * ZUNIT // 1000, 2 * ZUNIT, 3 * ZUNIT)]
    peak = -1
    count = 0
    # Large w: use the positive terms at w=3 and the first
    # (nonpositive) term at w=3. For bins 3 & 4 use only 1/5 p.
    hi = bound(q, 3 * ZUNIT, 0, 254 * ZUNIT // 1000, True)
    hi[0] = PUNIT
    far = -18 * int(np.maximum(PUNIT - cap - hi[: 2 * N], 0).sum())
    far += 12 * int(hi[2 * N : 4 * N].sum())
    far += 24 * (
        int(hi[4 * N : 7 * N].sum())
        + 8 * int(hi[7 * N : -1].sum())
        + 119 * N * int(hi[-1])
    )
    far = F(far, den) + F(317 * 254, 10**6)
    assert far < 0
    tol = F(35, 10000) if positive else F(45, 100000)
    while todo:
        a, b, u, v = todo.pop()
        val = area(a, b, u, v)
        if val <= tol:
            peak = max(peak, val)
            count += 1
            continue
        assert max(b - a, v - u) > 1, (a, b, u, v, float(val))
        if b - a > v - u:
            t = (a + b) // 2
            todo.extend([(a, t, u, v), (t, b, u, v)])
        else:
            t = (u + v) // 2
            todo.extend([(a, b, u, t), (a, b, t, v)])
    print(
        "cost boxes",
        count,
        "panels per unit",
        N,
        "normal CDF steps per unit",
        L,
        "tail bound",
        float(far),
        "on [2,3]",
        float(peak),
    )
    return peak


def check(fine):
    ctx.prec = 160 if fine else 100
    mixed()
    bank = Bank(fine)
    assert 2 * bank.d + (1 + real(F(6, 5))) * bank.e < real(F(317, 1000))
    assert F(6, 94) < F(254, 1000) ** 2
    over, ref = finite(bank)
    cost = boxes(fine)
    delayed = late()
    total, weak, rest = budgets(fine)
    # Same doublet for both large loadings: its oracle bonus is 7/6.
    cases = [
        5 + over + total + weak,
        5 + over + F(7, 6) + 2 * rest,
        5 + over + total + delayed + rest,
        7 + ref + 2 * cost,
    ]
    for k, val in zip(("weak", "same", "late", "distinct"), cases):
        print(k, "upper / h in 1e-9", -((-val * 10**9) // 1))
    assert max(cases) < F(7008, 1000)
    assert cases[-1] < F(70066, 10000)
    assert 2 * cost <= F(9, 10000)
    print(
        "PASS seven at 5 percent, two doublets and a singleton, nonpositive representatives"
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions, optionally --fine.")
    check(bool(sys.argv[1:]))

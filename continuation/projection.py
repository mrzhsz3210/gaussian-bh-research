"""Exact checks for the asymptotic constructions.

These test constants, algebra and finite BH analogues. They do not prove
uniform tail estimates, limit statements or any particular numerical L0.
"""

from fractions import Fraction as F
from itertools import product
from math import ceil, floor


def constants():
    # All h, G0 and H0 here are divided by D.  The last two tests on
    # E/A concern only the leading terms, after quantities o(1) vanish.
    m, kappa = 1024, 10**5
    a, h0, g0 = 10**30, 10**100, 10**55
    c, eta = F(1, 10**6), F(1, 10**7)
    assert g0**2 == kappa**2 * h0
    assert 16 * m * c < F(2, 100)
    assert 11**2 * 100**2 < eta**2 * a
    assert eta * a / 4 > 1000
    assert g0**2 > 4 * h0 * (125 + 100)
    assert c / 100 * g0 / 2 > 10 * a + 110
    assert 3 * m + 1 < 8000 and h0 - g0 > 20000
    exponent = 10**101
    assert exponent - 2 > 10 * a and 3 + h0 // 4 - exponent < -9000
    assert F(8, 10) * 2 > F(3, 2) and 1 + F(100, 10**55) + F(20, 10**5) < F(3, 2)
    tau = F(m, m - 1)
    assert tau * 8 * c < F(1, 10**5)
    h_slope = F(1, m - 1)
    assert h_slope < F(1, 1000)
    # H >= 4 H0 and H/20 <= z <= H/4.
    first = h_slope + F(2 * kappa + 302, 10**50) - F(99999, 100000 * 20)
    last = 8 * c * h_slope + 2 * c / 10**5 - eta / 4
    assert first < -F(4, 100) and last < -F(1, 10**8)
    assert m * (m - 1) * tau / m**2 == 1
    assert (m - 1) * tau**2 - m == tau
    assert F(10**12, 1) ** 2 / (10**5 * 50**2) > 100**2
    assert F(10**4 * 10**12, 1) > F(100**2 * 200 * 4, 3)
    print("rational margins including s=0 and s=A", first < -F(1, 25), last)


def arithmetic():
    # The two algebraic regions in the conditional tail calculation.
    counts = [0, 0]
    for vk, x, y in product(range(1, 13), range(4, 13), range(13)):
        if y > x:
            continue
        v, big, u = F(vk, 12), F(7), F(x - y)
        d, delta = F(x**2, 2) - big, F(x**2 - y**2, 2)
        lhs = v * big - max(v * x - u, 0) ** 2 / (2 * v)
        if u <= v * x:
            assert lhs == delta - v * d - (1 - v) * u**2 / (2 * v)
            counts[0] += 1
        else:
            assert lhs == v * big <= delta - v * d
            counts[1] += 1
    print("two conditional exponent regimes", *counts)
    # Recover the full leaf including its bottom block. A projection is independent
    # of the omitted variable as an algebraic expression.
    checked = rejected = 0
    for m in (3, 4):
        tau = F(m, m - 1)
        for samples in product(range(-3, 4), repeat=m + 1):
            y, p = sum(samples), samples[1:]
            z = [samples[0] + tau * (sum(p) - v) for v in p]
            assert sum(z) == m * y
            cuts = [ceil(v) for v in z]
            assert all(v <= t for v, t in zip(z, cuts))
            assert y <= F(sum(cuts), m) < y + 1
            # Coarse tests of the tight, nonpositive sum condition.
            grid = [ceil(16 * (v - y - F(1, 4))) for v in z]
            assert sum(grid) <= 0
            assert all(v <= y + F(1, 4) + F(t, 16) for v, t in zip(z, grid))
            # Perturb the integer cuts while preserving their average.
            cuts[0] -= 3
            cuts[1] += 3
            if y > 0:
                assert any(v > u for v, u in zip(z, [t - y for t in cuts]))
                rejected += 1
            checked += 1
    print("omission and cutoff tuples", checked, "forced misses", rejected)
    count = 0
    for indices in product(range(9), repeat=4):
        cells = [[F(-1), F(n, 6), F(-2)] for n in indices]
        total = sum(max(row) for row in cells)
        failures = sum(floor(13 * max(v, 0)) for row in cells for v in row)
        assert 13 * total - len(cells) <= failures <= 13 * total
        for t in (F(2), F(10, 3)):
            offset = ceil(13 * t)
            if total <= t:
                assert failures <= offset
            if 13 * (total - t) >= len(cells) + 2:
                assert failures >= offset + 1
        count += 1
    print("integer ramp tables", count)


def actual_bh(values):
    ordered = sorted(values)
    rank = max((j for j, v in enumerate(ordered, 1) if v <= j), default=0)
    assert sum(v <= rank for v in values) == rank
    return rank


def scheduled(expiring):
    # Toy integer thresholds. Two duplicated true nulls in the target
    # leaf, two in the other leaf, and one possible early clipped value.
    # Large gaps leave room for a 5-vote deficit. The compensation at
    # the first checkpoint can create a feasible non-checkpoint rank.
    K, n = 128, 2
    ends = (
        [(12,), (22, 30), (40, 48), (58,)] if expiring else [(12,), (22,), (40,), (58,)]
    )
    checks = [(p, j) for j, group in enumerate(ends) for p in group]
    checked = rescued = between = expired = 0
    late = K + 1
    for target, group in enumerate(ends):
        for active in group:
            for other in range(2 * group[0] + 1, K + 2):
                for tail in (False, True):
                    # Second leaf contributes either its truths or an
                    # early clipped value, never both at a small threshold.
                    extra = [late, late, other] if tail else [other, other, late]
                    for mode in range(8):
                        vals = [group[0]] * n + extra
                        without = list(vals)
                        allocated = 0
                        for k, (point, j) in enumerate(checks):
                            offset = 2 if expiring and j == 0 else 0
                            count = point - n + offset - allocated
                            allocated += count
                            next_point = (
                                checks[k + 1][0]
                                if expiring and k + 1 < len(checks)
                                else late
                            )
                            if j < target:
                                missing = (mode & 1) if expiring else 0
                            elif j == target:
                                missing = (
                                    min(offset, mode)
                                    if point == active
                                    else 1 + (mode & 1)
                                )
                            else:
                                missing = 1 + ((mode >> 1) & 1)
                            weak = missing
                            if j > target and other <= 2 * ends[j][0]:
                                missing = 5 + (mode >> 2)
                            assert 0 <= missing <= count
                            vals.extend(
                                [point] * (count - missing) + [next_point] * missing
                            )
                            without.extend(
                                [point] * (count - weak) + [next_point] * weak
                            )
                            if expiring and missing and next_point != late:
                                expired += 1
                        vals += [late] * (K - len(vals))
                        without += [late] * (K - len(without))
                        assert len(vals) == len(without) == K
                        rank = actual_bh(vals)
                        assert (
                            active
                            <= rank
                            <= group[-1] + (2 if expiring and not target else 0)
                        )
                        if not expiring:
                            assert rank == active
                        between += rank not in {p for p, _ in checks}
                        rescued += actual_bh(without) > rank
                        checked += 1
    assert rescued > 0
    assert bool(between) == bool(expired) == expiring
    print(
        "expiring" if expiring else "persistent",
        "checks",
        checked,
        "intermediate ranks",
        between,
        "larger ranks without large deficits",
        rescued,
    )


def direct_margins():
    # Deterministic inequalities shared by all growth paths.
    assert 2 * 10**6 * 10**5 < 10**12
    assert F(10**6, 100 * 4) * F(100, 102) > 100
    count = 0
    for j in range(1, 11):
        delta = F(j, 1000)
        alpha = 1 + 2 * delta
        beta = 1 + delta
        eps = delta / 10
        cutoff = 2 * alpha - eps
        assert cutoff**2 / (4 * alpha) - beta >= delta - eps
        assert 2 * alpha * F(8, 5) + eps < 4
        for h in range(21):
            t = F(h, 20)
            # t is the proportion of shared labels s/A.
            assert 1 - beta * t - (alpha - 2 * eps) * (1 - t) <= -delta
            for v in range(1, 21):
                w = F(v, 20)
                for z in range(21):
                    b = F(z, 20)
                    assert max(w - (1 - b), 0) ** 2 / (2 * w) >= w / 2 - (1 - b * b) / 2
                    count += 1
    print("single-scale exponent and margin cases", count)


def sparse_extremes():
    # L>5 log K. Constants in the common-coordinate construction.
    assert F(13, 2) ** 2 / 16 > 2 + F(3, 5)
    assert F(3, 2) ** 2 / 16 * 100 > 12
    assert 401 + 5 < 5000 - 1
    count = 0
    for a in range(1, 101):
        for s in range(a + 1):
            w = a - s
            loss = F(max(8 * w - a - 1, 0) ** 2, 32 * w) if w else F(0)
            assert a - 2 * s - loss <= F(1 - a, 2)
            assert loss >= 2 * w - F(a + 1, 2)
            count += 1
    print("common-coordinate overlap exponents", count)

    # Small integer model. Each of 3 positions has 4 cells. A common
    # cell and exactly one cell per position are in range. Test the
    # actual scheduled p-values by sorting, including non-checkpoint
    # ranks and the final unanswered deficit.
    k0, n = 56, 56
    checkpoints = [k0 + 120 * i for i in range(1, 5)]
    end = checkpoints[-1] + 150
    count = inside = 0
    for target in range(4):
        for labels in product(range(4), repeat=3):
            for raw in product(range(1, 5), repeat=4):
                # Each active quantity has 4 possible nonzero floors.
                levels = [raw[0]] + [
                    raw[i + 1] if labels[i] == a else 0
                    for i in range(3)
                    for a in range(4)
                ]
                assert sum(levels) == sum(raw)
                vals = [checkpoints[target]] * n
                allocated = 0
                for j, k in enumerate(checkpoints):
                    after = checkpoints[j + 1] if j < 3 else end + 1
                    quota = sum(raw) + (target - j) * 2 + (1 if j == target else 0)
                    assert quota >= -2
                    quota = max(quota, 0)
                    new = k - n + quota - allocated
                    allocated += new
                    assert new >= 4 * len(levels)
                    for item in levels:
                        vals.extend([after if u <= item else k for u in range(1, 5)])
                    vals.extend([k] * (new - 4 * len(levels)))
                assert len(vals) <= end
                vals.extend([end + 1] * (end - len(vals)))
                rank = actual_bh(vals)
                assert rank == checkpoints[target] + 1
                inside += rank not in checkpoints
                count += 1
    print("common-coordinate direct ranks", count, "intermediate", inside)

    # Verify the rank split in the upper bound by counting rejected
    # true bins and the actual number of false rejections.
    tested = 0
    from itertools import combinations_with_replacement

    for k in range(2, 9):
        for m in range(1, k):
            for passed in range(m + 1):
                for data in combinations_with_replacement(range(1, k + 2), k - m):
                    r = actual_bh([0] * passed + [k + 1] * (m - passed) + list(data))
                    v = sum(t <= r for t in data)
                    if r > 2 * m:
                        assert v * 2 > r and sum(t <= 2 * v for t in data) >= v
                    else:
                        assert F(v, max(r, 1)) <= sum(
                            F(1, t) for t in data if t <= 2 * m
                        )
                    tested += 1
    print("two rank regimes, sorted finite configurations", tested)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    constants()
    arithmetic()
    scheduled(False)
    scheduled(True)
    sparse_extremes()
    direct_margins()
    print("PASS exact margins and finite illustration only; asymptotics require review")

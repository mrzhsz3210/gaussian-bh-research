"""Proof by dimension ranges including clipped multilevel witnesses.

Uses the constants from uniform.py as mathematical inputs. The reproduction
driver also runs that separate checker. All lower bounds are rational.
"""

from fractions import Fraction as F
from itertools import pairwise, product
from math import comb

from flint import ctx

from all_dimensions import layer, loglower
from all_dimensions import report as log_row
from blocks import best_simple
from global_bound import best, orientation, real
from uniform import CLIPPED, TARGETS, P

BOTH = max(P, 2 * CLIPPED)


def report(label, low, high):
    assert low > high + F(1, 50)
    log_row(label, low, high)


def record_upper(k, c, w):
    j = 0
    while c**j < k:
        j += 1
    assert c ** (j - 1) < k <= c**j and c > 1 and 0 < w < 1
    return c * (1 + P * c * (j + 1) / w) / (1 - w / 2)


def middle():
    ctx.prec = 128
    u = orientation(450, P, 100, 160)
    W = best(450, 450, P, ctx.prec)
    assert u < F(201, 100000) and W < real(F(285, 10**6))
    print("K*=450, orientation ceiling", u, "weight interval", W)
    first = min(best_simple(k, P)[0] for k in range(8, 51))
    report("8..50", first, 1 + 49 * F(285, 10**6) * (1 + 48 * F(201, 100000)))
    low = F(4, 5) + F(4, 5) * (1 - F(4, 51)) * F(5, 7) * (1 - BOTH) * (
        1 - F(94, 5) * BOTH
    )
    high = 1 + 449 * F(285, 10**6) * (1 + 448 * F(201, 100000))
    report("51..450", low, high)
    prev = 451
    for start, stop, n, m, r, c, w in [
        (451, 1000, 15, 5, 0, 119, 35),
        (1000, 4000, 21, 6, 0, 120, 38),
        (4000, 10000, 40, 11, 0, 121, 39),
        (10000, 10**5, 31, 9, 50, 122, 41),
        (10**5, 10**8, 81, 19, 100, 126, 47),
        (10**8, 10**20, 600, 60, 500, 135, 59),
    ]:
        assert prev == start < stop
        prev = stop
        if r:
            small = large = r
            remainder = r * (n + m) - 1
        else:
            small, large = start // (n + m), (stop - 1) // (n + m)
            remainder = n + m - 1
        mass = 1 - F(remainder, start)
        event = (1 - BOTH) * (1 - BOTH * F(n + large * m, n + m))
        assert 0 < event < 1 and 0 < mass < 1
        core = F(n, n + m) * (1 + event * layer(small, n, m))
        assert core > 1
        low = 1 + mass * (core - 1)
        report(
            str(start) + ".." + str(stop - 1),
            low,
            record_upper(stop, F(c, 100), F(w, 100)),
        )
    assert prev == 10**20


def power_lower(r, z):
    # At z*r<1 the binomial expansion has decreasing absolute terms.
    assert 0 < z * r < 1 and r >= 8
    return sum((-z) ** j * comb(r, j) for j in range(8))


def large(clip):
    p = CLIPPED if clip else P
    r, n = 10**6, 10**9
    x = 78 if clip else 107
    m = (x - 1) * 1000
    assert n + m * r == x * n and m < n
    ratio = F(n + (m + 1) * r, n + r)
    assert 64 < ratio < 128
    S = 6 * loglower(F(2)) + loglower(ratio / 64)
    assert S > 4
    if clip:
        y = (3 * x + (x - 1) / S) / 2
        evt = (1 - p - p * x / r) * power_lower(r, p * y / r) - (p * (x - 1)) ** 2 / 8
    else:
        evt = (1 - p) * power_lower(r, p * x / r)
    cap = 10**12
    print(
        "Clipped" if clip else "Unclipped",
        "S, event floor (1e-12)",
        S * cap // 1,
        evt * cap // 1,
    )
    assert 0 < evt < 1
    core = F(n, n + m) * (1 + evt * S)
    assert core > 1
    low = 1 + (1 - F(r * (n + m), 10**20)) * (core - 1)
    report(">=10^20", low, TARGETS[p])


def direct(r, n, m, b, d):
    # Small instances: every other uniform is binned at all actual BH
    # thresholds and every half-step cutoff used for the new event.
    # Integers below are measured in half threshold steps (h/2).
    k = b * r * (n + m) + d
    h = F(1, 20 * k)
    levels = [b * (n + j * r) for j in range(m + 1)]
    a = levels[-1]
    den = 2 * 20 * k
    cuts = {0, den}
    cuts.update(2 * j for j in range(1, k + 1))
    cuts.update(den - 2 * j for j in range(1, a + 1))
    cuts.update(den - a - levels[j + 1] for j in range(m))
    cells = [(x + 1, y - x) for x, y in pairwise(sorted(cuts))]

    def upper_bin(u):  # evaluate strict complement threshold inside cell
        return den - u + 1

    fillers = cells if d else [(den // 2, den)]
    count = 0
    hits = [0] * m
    lifts = [F(0)] * m
    total = 0
    for sample in product(cells, repeat=r - 1):
        xs = [u for u, w in sample]
        mass = 1
        labels = [0] * (b * n)
        for u, w in sample:
            mass *= w
            labels.extend([u] * (b * n))
            for j in range(m):
                cut = 2 * levels[j + 1] if u > 2 * levels[j] else den
                labels.extend([min(cut, upper_bin(u))] * b)
        for xf, mf in fillers:
            prob = mass * mf
            total += prob
            count += 1
            others = xs + ([xf] if d else [])
            active = [u for u in xs for _ in range(b * n)] + [xf] * d
            base = all(u > 2 * (a + s) for s, u in enumerate(sorted(active), 1))
            ranks = []
            for j in range(m + 1):
                vals = (
                    labels
                    + [xf] * d
                    + [2 * t for t in levels[1 : j + 1] for _ in range(b)]
                    + [den] * (b * (m - j))
                )
                assert len(vals) == k
                rank = max(s for s, u in enumerate(sorted(vals), 1) if u <= 2 * s)
                assert rank >= levels[j]
                ranks.append(rank)
            for j in range(m):
                limit = a + levels[j + 1]
                event = base and all(upper_bin(u) > limit for u in others)
                event = event and sum(upper_bin(u) <= 2 * a for u in others) <= 1
                if event:
                    assert ranks[j] == levels[j]
                    hits[j] += prob
                gain = levels[j] * (F(1, ranks[j]) - F(1, ranks[j + 1]))
                assert gain >= (F(r, n + (j + 1) * r) if event else 0)
                lifts[j] += gain * prob
    assert total == den**r
    N = r - 1 + int(bool(d))
    for j in range(m):
        th = F(a + levels[j + 1], 2) * h
        pr = (1 - a * h - th) ** (N - 1) * (1 - k * h - th) - comb(N, 2) * (
            a * h - th
        ) ** 2
        assert F(hits[j], total) >= pr
        assert lifts[j] / total >= F(r, n + (j + 1) * r) * pr
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    middle()
    large(False)
    large(True)
    cases = [
        (2, 2, 2, 1, 0),
        (2, 3, 2, 1, 1),
        (3, 2, 2, 1, 0),
        (3, 3, 3, 1, 1),
        (2, 4, 4, 2, 2),
        (3, 3, 2, 2, 0),
        (4, 2, 2, 1, 0),
    ]
    print(
        "PASS direct clipped increment event,", sum(direct(*t) for t in cases), "cells"
    )
    print("PASS gap above q/50 for K >= 8 through", P, "and clipped through", CLIPPED)

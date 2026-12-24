"""Exact finite cross-checks for banks.md through dense.md, not an asymptotic proof."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil


def margins():
    gamma = F(1, 10**7)
    m = 128
    U = 65536  # units of D, taking D >= 1 in the rounding allowances
    assert (1 - 8 * m * gamma) / m > F(".0078")
    assert 1 / F(m) + 8 * m * gamma < F(".008")
    assert 1 + 8 * m * gamma / F(".0078") < F("1.02")
    assert 1 / F("1.02") / 8 > F(1, 10)
    assert F("1.02") / 16 < F(1, 8)
    assert (1 + gamma / 16) ** 2 < 1 + gamma / 2
    assert F("1.37") ** 2 < F("1.88")
    assert 2 / (1 + F("1.37")) < F(".85")
    assert 300 * F(".289") ** 2 > 25
    assert 2 * F("1.37") - F(".289") > F("2.42")
    assert F(2 * 3) + F(".289") < 7 and 3**2 > 1 + 6
    assert (2 * (1 + gamma) + F(".289")) ** 2 / 4 < F("1.32")
    assert (F("1.21") ** 2 - F("1.42")) * 300 > 13
    assert F("1.42") * 600 + 1 < 855
    assert 25 * F(127, 128) / 4 > 5
    assert (F("1.42") - F("1.32")) * 300 == 30
    assert 122 / F(256) > F(".47")
    assert F(".5") - F(".91") + F("4.2") / 256 + F(".7") * F(".555") < F("-.005")
    lo, hi = F("1.4142"), F("1.4143")
    assert lo**2 < 2 < hi**2
    assert -122 * lo / 256 + F(".555") < F("-.11")
    assert F(".555") * U - 13 > F(".55") * U
    assert F(".46") * U - 14 > F(".44") * U
    assert (F(".55") - F(".44")) * U > 11
    assert F(".999") / 16 - F(4, 127) > F(".02")
    assert F(".1") - F(".001") * 2 - F(4, 127) > F(".02")
    assert F(".15") * F(".55") * U - 1828 > 100
    assert F(".15") * F(".12") > F(".013")
    assert F("1.1") / F("1.35") < F(".815")
    assert F(".185") > 1 / (4 * lo)  # positive derivative from H=2U
    assert 1 - 1 / F("1.35") > 1 / (4 * lo)
    assert F(".09") * U - 1000 > 100
    assert 66998 - U // 4 - 1000 > 0
    assert 861 - 1800 < -900 and 1 + U - 66998 < -900
    assert 3 * m + 1 < 900
    # H=2U and H>=4U for the precise grid. The remaining ratios decrease.
    assert 136 * hi / 256 + F(2, 127) + F(11, U) < F(".78")
    assert F(136, 512) + F(1, 127) + F(11, 4 * U) < F(".28")
    assert F(".28") * F("2.7") < F(".92")
    assert 2 * (1 - 1 / F("1.35")) - hi / 2 - F(1, U) > F("-.25")
    assert F(".185") * 2 - hi / 2 + F(".44") - F(1, U) > F(".09")
    for h, sqrt_h in [(1, F(1)), (2, hi)]:
        d = F(".55") if h == 1 else F(".4") * h
        assert F(".2") * h - sqrt_h / 2 + F(".44") - F(1, U) > F(".1")
        # Both strict inequalities in dense.md (5), scaled by U.
        assert F(".999") * d / 11 - F(10, U) > 10 * sqrt_h / 256
        assert F(".999") * d > 128 * sqrt_h / 256 + F(h, 127) + F(16, U)


def projection():
    cases = 0
    for m in [2, 3, 4, 5]:
        # One digit from every block, with a distinguished maximal choice.
        choices = [(2 * j + 1, 2 * j - 3, 2 * j) for j in range(m)]
        values = list(product(*choices))
        base = 7
        selected = values[0]
        y = base + sum(selected)
        assert sum(F(2) ** (base + sum(v) - y) for v in values) == F(25, 16) ** m
        seen = [dict() for _ in range(m)]
        for v in values:
            z = []
            for j in range(m):
                key = v[:j] + v[j + 1 :]
                value = base + F(m, m - 1) * sum(key)
                assert seen[j].setdefault(key, value) == value
                z.append(value)
            assert sum(z) == m * (base + sum(v))
            cases += 1
        assert all(len(row) == 3 ** (m - 1) for row in seen)
        maxima = [max(row.values()) for row in seen]
        assert sum(maxima) == m * y
        for scale in [5, 8, 11, 64, 139]:
            allowed = y + F(1, scale)
            p = [ceil(scale * (v - allowed)) for v in maxima]
            assert sum(p) <= 0
            assert all(v <= allowed + F(k, scale) for v, k in zip(maxima, p))
            lower = y - F(1, scale)
            assert sum(ceil(scale * (v - lower)) for v in maxima) > 0
    return cases

def ledger():
    # Use integer first-passing ranks. A value and its complement sum to cap.
    K, n, r = 55, 8, 4
    cap = 10 * K
    ranks = (10, 15, 19, 24, 28)
    starts = (n,) + ranks[:-1]
    ends = ranks[1:] + (cap,)
    offset = (1, 0, 0, 0, 0)
    plan = [k - n + o for k, o in zip(ranks, offset)]
    new = [a - b for a, b in zip(plan, [0] + plan[:-1])]
    assert new == [3, 4, 4, 5, 4]
    assert all(a < b < 2 * a for a, b in zip(starts, ranks))
    assert ceil((K - n * r) / r) < n
    tested = 0
    pool = (1, 9, 14, 19, 24, 28, 34, cap - 18, cap - 10, cap - 1)
    for j0, lead in enumerate(ranks):
        for others in combinations_with_replacement(pool, r - 1):
            true = (lead,) + others
            complement = [cap - u for u in true]
            truth = [v for v in true for _ in range(n)]
            markers = []
            late_loss = []
            for j in [3, 4]:
                lost = [u <= starts[j] for u in true]
                late_loss.append(sum(lost))
                markers.extend(
                    min(ends[j] if miss else ranks[j], v)
                    for miss, v in zip(lost, complement)
                )
            fixed = [min(ranks[3], complement[0]), *complement[1:]]
            counts = Counter(markers + fixed + truth)
            prefix = []
            hits = 0
            for i in range(1, K + 1):
                hits += counts[i]
                prefix.append(hits)
            competing = [
                sum(min(u, cap - u) <= 2 * k for u in others) for k in ranks
            ]
            for early in product(range(4), range(5), range(5)):
                loss = (*early, *late_loss)
                alt = []
                for j, missing in enumerate(early):
                    alt.extend([ends[j]] * missing + [ranks[j]] * (new[j] - missing))
                full = truth + markers + fixed + alt
                assert len(full) == K
                direct = max([0] + [a for a, u in enumerate(sorted(full), 1) if u <= a])
                tally = 0
                for j, k in enumerate(ranks):
                    raw = plan[j] - loss[j] + n
                    good = competing[j] == 0 and loss[j] <= offset[j]
                    original = sum(u <= k for u in alt)
                    for a in range(k, min(ends[j], K + 1)):
                        tot = prefix[a - 1] + original
                        assert tot <= raw + 2 * n * competing[j]
                        if j >= j0 and good:
                            assert tot >= k
                        if loss[j] > offset[j] + 2 * n * competing[j]:
                            assert tot < a
                        if tot >= a:
                            tally = a
                if loss[j0] <= offset[j0]:
                    assert direct >= lead
                assert direct == tally or (direct < ranks[0] and not tally)
                tested += 1
    return tested


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    margins()
    print("strict rational margins PASS")
    print("product addresses", projection())
    print("integer BH and clipping cases", ledger())
    print("PASS exact finite checks only")


if __name__ == "__main__":
    main()

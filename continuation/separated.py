"""Seven at 5%, with weak dependence between nearly coincident groups.
See separated.md. Only deterministic continuations of previous checks.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise

import numpy as np
from flint import arb, ctx

from costgrid import S, dual, fees, z
from directions import E as EPS
from directions import doublets, four, triples
from families import PATTERNS, double_signal, excess
from global_bound import density, real, tail
from seven_upper import Bank, cdf, ceil
from turns import boxes, finite, late
from weak_positive import inflation

# Upper bounds used again for wider within-group angles in compression.py.
GROUP_LIMITS = {
    (1, 1, 2): 6984148,
    (1, 1, 1, 2): 6981651,
    (1, 1, 3): 6946285,
    (1, 1, 1, 1, 2): 6983712,
    (1, 1, 1, 3): 6989019,
    (1, 1, 2, 2): 6913792,
    (1, 1, 4): 6958587,
    (1, 2, 3): 6919667,
    (2, 2, 2): 6839156,
}
ISO_LIMIT = F(6757726, 10**6)
TILT_LIMIT = F(19874, 10**6)


@lru_cache(None)
def residual(N, count, eps):
    # For a distinguished loading x, bound the sum of other positive
    # squared loadings by both the total budget minus x^2 and the
    # residual projection bound at the left endpoint.
    b = (1 + (count - 1) * eps) * N
    e = real(eps)
    r = (arb(count - 1)).sqrt() * e
    budget = b.numerator // b.denominator
    out = []
    for i in range(N + 1):
        w = r + ((1 + (count - 2) * e) * (N - i) / N).sqrt()
        out.append(min(budget - i, ceil(w * w * N)))
    assert out[0] == budget and min(out) >= 0
    return tuple(out)


def single(ws, fine):
    # Consider each possible largest direction. No need to force the
    # distinguished coordinate actually to be largest.
    N, L = (6000, 480) if fine else (4000, 240)
    rest = residual(N, len(ws), EPS)
    # Allow each weight to be the distinguished index,
    # plus the alternative case where another one exceeds the pivot.
    answer = 0
    for s in set(ws):
        vals = list(ws)
        vals.remove(s)

        def tab(v):
            return np.pad(fees(v, 1, N, L), (0, rest[0] - N), mode="edge")

        a = tab(s)
        others = tab(vals[0])
        for v in vals[1:]:
            others = dual(others, tab(v))
        pivot = 81 * N // 100
        answer = max(
            answer, max(int(a[i]) + int(others[rest[i]]) for i in range(pivot, N + 1))
        )

    def low(s):
        t = tab(s)
        return np.minimum(t, t[pivot - 1])

    v = low(ws[0])
    for s in ws[1:]:
        v = dual(v, low(s))
    return F(max(answer, int(v[-1])), S)


def rotated(bank, fine, inflate):
    over, _, ref = finite(bank, EPS, inflate[3])
    box = boxes(fine, True)
    allsig, small, add = doublets(fine)
    e = real(EPS)
    alpha = e / (1 - e * e).sqrt()
    # Load on a third coordinate <= sqrt(1-x^2)+eps, so an additive
    # penalty from the derivative of f(t)=t/sqrt(1-t^2) suffices.
    u = (arb(6) / 100).sqrt() + e
    drift = e / ((1 - u * u) ** 3).sqrt()
    slopes = 2 * bank.d + (1 + arb(6) / 5) * bank.e
    assert slopes < arb(317) / 1000
    # Bound the two rare competitors in the first four bins, and
    # the late overlap in the next three. At X>5 discard the negative
    # charge on bin 1 or 2 instead of imposing a uniform bound there.
    assert cdf(5 * e - z(7)) + cdf(5 * e - z(5)) < arb(96) / 1000
    assert cdf(5 * e - z(7)) + cdf(5 * e - z(1)) < arb(65) / 1000
    assert z(4) < 5
    extra = (
        slopes * drift
        + (bank.d + bank.e + arb(12) / 5 * bank.e) * alpha
        + 42 * tail(arb(5))
    )
    fee = F(ceil(extra * S), S)
    print(
        "rotation increment",
        float(fee),
        "one-signal bounds",
        *[float(v) for v in (allsig, small, add)],
    )
    cases = [
        5 + over + allsig + small,
        5 + over + F(7, 6) + 2 * add,
        5 + over + allsig + late() + add,
        7 + ref + 2 * (box + fee),
        # The distinct, nonpositive branch is checked in turns.py.
        F(70066, 10000),
    ]
    assert max(cases[:3]) - over <= ISO_LIMIT
    assert cases[3] - 7 - ref <= TILT_LIMIT
    print("rotation cases", *[float(v) for v in cases])
    return max(cases)


def boundary(k, l, n, s, u):
    # Share the loss among the v earlier true rejections.
    m = 7 - n
    return max(
        [F(0)]
        + [
            F(1, r) - F(s + max(v, k - s - m), v * k)
            for r in range(l, k - s + 1)
            for v in range(u, min(r, n - s) + 1)
        ]
    )


CLOSE = F(9999, 10000)


@lru_cache(None)
def one_group(ws, index, threshold):
    n, s = sum(ws), ws[index]
    if s == 1:
        return F(0)
    arc = real(threshold).acos()
    length = (2 * (1 - real(threshold))).sqrt()
    gap = min(z(j) - z(j + 1) for j in range(1, 7))
    price = s * (s - 1) * tail(gap / length) * 140
    corr = real(EPS) / (arc / 2).cos()
    for j, group in enumerate(ws):
        if j == index:
            continue
        for k in range(s + 2, 8):
            row = [boundary(k, l, n, s, group) for l in range(1, k - s + 2)]
            assert row[-1] == 0
            x0 = density(z(k))
            for l, (u, v) in enumerate(pairwise(row), 1):
                assert u >= v
                x = z(l) - corr * z(k)
                assert x > 0
                # Average the two orientations of the same arc.
                price += (s - 1) * group * 70 * arc * x0 * density(x) * real(u - v)
    return F(ceil(price * 10**12), 10**12)


def rounding(ws, threshold):
    return sum(one_group(ws, j, threshold) for j in range(len(ws)))


def check(fine):
    ctx.prec = 160 if fine else 100
    bank = Bank(fine)
    inflate = {
        k: inflation(k, EPS * (k - 1), (835, 865, 910)[: k - 2])[-1] for k in (3, 4, 5)
    }
    print("higher overlaps", inflate)
    totals = {}
    unc = excess(bank, (1, 1, 1, 1), 3, EPS, inflate)
    no_repeats = 4 + four(fine) + unc
    print("four singleton overlap", float(unc), "upper / h", float(no_repeats))
    assert no_repeats < 7
    totals[1, 2, 2] = rotated(bank, fine, inflate)
    for ws in PATTERNS:
        m = 7 - sum(ws)
        o = excess(bank, ws, m, EPS, inflate)
        if m == 1:
            p = single(ws, fine)
        elif m == 2:
            p = double_signal(ws[-1], fine, EPS, residual)
        else:
            p = triples(fine)
        totals[ws] = o + p + sum(ws)
        assert totals[ws] <= F(GROUP_LIMITS[ws], 10**6)
        print("groups", ws, "upper / h", float(totals[ws]))
    print("largest exact representative bound", float(max(totals.values())))
    peak = F(0)
    assert 2 * CLOSE**2 - 1 > EPS
    for ws, base in totals.items():
        fee = rounding(ws, CLOSE)
        val = base + fee
        peak = max(peak, val)
        print(
            ws,
            "rounding / h",
            float(fee),
            "upper / h times 1e9",
            -((-val * 10**9) // 1),
        )
    print("all cases with >=3 groups and at least one pair", float(peak))
    assert max(totals.values()) <= F(70066, 10000)
    for ws, base in totals.items():
        val = base + rounding(ws, CLOSE)
        if ws != (1, 2, 2):
            assert val < 7
    assert peak < F(7019445, 1000000)
    print("PASS seven at 5 percent, no intermediate true correlation")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions, optionally --fine.")
    check(bool(sys.argv[1:]))

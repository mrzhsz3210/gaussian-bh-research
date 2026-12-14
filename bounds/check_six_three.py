"""Three true nulls among six tests over 0.049900 <= q <= 0.050117.
Switch paths and bivariate prices. See six-three.md.
"""

import json
from bisect import bisect_left
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from curves import P, ball, knots, need, quant, table_column
from flint import arb, ctx

S = 120000
A = F(499, 60000)
B = F(50117, 6000000)
EDGES = [(0, 1), (1, 2), (0, 2)]
XY = list(combinations_with_replacement(range(1, 7), 2))
# Key equals twice the path intercept. Entries are six times the switch weights.
SW = {
    0: [0] * 9,
    3: [3, 0, 0, 0, 3, 0, 0, 0, 3],
    7: [9, 0, 0, 0, 3, 6, 0, 0, 9],
    8: [10, 1, 0, 0, 3, 8, 0, 0, 11],
}
FILE = Path(__file__).with_name("prices-six-three.json")


def paths():
    old = list(combinations_with_replacement(range(2, 6), 4))
    seq = sorted(set(old + [s[::-1] for s in old]))
    moves = np.array(
        [[int(s[k] > j >= s[k + 1]) for k in range(3) for j in range(2, 5)] for s in seq],
        dtype=np.int64,
    )
    ids = np.array(list(product(range(len(seq)), repeat=3)), dtype=np.int64)
    state = np.array(seq, dtype=np.int64)[ids]
    loss = np.full(len(ids), 25, dtype=np.int64)
    for k in range(4):
        rank = np.ones(len(ids), dtype=np.int64)
        for r in (2, 3, 4):
            rank[(state[:, :, k] <= r).sum(axis=1) >= r - 1] = r
        loss -= np.where(rank >= k + 1, 12 // rank, 0)
    for t, w in SW.items():
        c = sum(w[:3])
        need(all(sum(w[k : k + 3]) == c for k in (3, 6)) and min(w) >= 0, "step costs")
        charges = moves @ np.array(w, dtype=np.int64)
        need(charges.max() <= c, "one path charge")
        need(np.all(6 * loss + charges[ids].sum(axis=1) >= 3 * t), "triple paths")
    print("PASS", len(seq), "monotone paths per signal,", len(ids), "labelled path triples")


def discrete(t2, W):
    need(W.shape == (3, 6, 6) and np.max(np.abs(W)) <= 3 * S, "weights")
    for b in product(range(1, 8), repeat=3):
        oracle = max(
            [F(0)] + [F(j, max(j, v)) for j, v in enumerate(sorted(b), 1) if v <= j + 3]
        )
        single = sum(F(1, j) for j in b if j <= 4)
        bad = sum(v == 1 and (sum(u <= 5 for u in b) > 1 or max(b) < 7) for v in b)
        charge = sum(
            int(W[k, b[i] - 1, b[j] - 1])
            for k, (i, j) in enumerate(EDGES)
            if max(b[i], b[j]) <= 6
        )
        need(S * (oracle - single + F(t2, 24) * bad) <= charge, "three-bin oracle")


@lru_cache(None)
def raw(h, negative):
    vals = [table_column(h, i, j, negative, limit=6) for i, j in XY]
    lo, hi = [np.stack(x, axis=1) for x in zip(*vals)]
    if not negative:
        lo, hi = lo[::-1], hi[::-1]
    need(lo.min() >= -P and hi.max() <= 7 * P and np.all(lo <= hi), "table sizes")
    return lo, hi


def endpoint(lo, hi, k):
    # Bracket a band boundary with verified comparisons before interpolation.
    x = knots()
    if k == 0:
        return 0, lo[0], hi[0]
    if k == 256:
        return len(x) - 1, lo[-1], hi[-1]
    u = (arb(k) / 1024).tan_pi()
    j = bisect_left(x, F(str(float(u))))
    w = (u - ball(x[j - 1])) / ball(x[j] - x[j - 1])
    need(0 < w < 1, "angular bracket")

    def bound(table, sign):
        values = []
        for l, r in zip(table[j - 1], table[j]):
            value = int(l) + int(r - l) * w
            q = int((sign * value).upper().ceil().unique_fmpz())
            values.append(sign * q)
        return np.array(values, dtype=np.int64)

    return j, bound(lo, -1), bound(hi, 1)


@lru_cache(64)
def positive(k, l):
    lo, hi = raw(B, False)
    i, a, b = endpoint(lo, hi, k)
    j, c, d = endpoint(lo, hi, l)
    # When the lower boundary is zero, the omitted short segment is covered
    # by the first padded knot. Including boundary knots twice is harmless.
    return np.vstack((a, lo[i:j], c)), np.vstack((b, hi[i:j], d))


def dot(low, high, w):
    need(
        np.all(high >= low) and 7 * P * sum(abs(int(v)) for v in w) < 2**63, "safe dot product"
    )
    return high @ np.maximum(0, w) + low @ np.minimum(0, w)


def diffweight(matrix):
    d = np.diff(np.diff(matrix, axis=0, append=0), axis=1, append=0)
    return np.array(
        [d[i - 1, j - 1] + (d[j - 1, i - 1] if i != j else 0) for i, j in XY], dtype=np.int64
    )


def edgeprice(low, high, w, t2):
    coeff = diffweight(w)
    best = []
    if low < 256:
        a, b = positive(low, min(high, 256))
        best.append((B / A) * int(dot(a, b, coeff).max()))
    if high > 256:
        need(low <= 256 and high == 512, "full negative branch")
        l, r = raw(B, True)
        early = raw(A, True)[0]
        # Delta = sum over 5,6 of C(4,j)-C(3,j)-C(1,j).
        delta = sum(
            r[:, XY.index((4, j))] - early[:, XY.index((3, j))] - early[:, XY.index((1, j))]
            for j in (5, 6)
        )
        factor = B / A
        values = dot(l, r, coeff)
        # Python integers are used for this last combination.
        best.append(
            F(
                max(
                    factor.numerator * int(val)
                    + factor.denominator * (S * t2 // 12) * max(0, int(u))
                    for val, u in zip(values, delta)
                ),
                factor.denominator,
            )
        )
    return max(best) / (S * P)


@lru_cache(None)
def direction(nodes):
    h = ball(B)
    normal = (2 * arb.pi()).sqrt()
    v = [arb(0)]
    for j in range(1, 5):
        z = quant(B, j)
        v.append((-z * z / 2).exp() / (h * normal))
    differences = [2 * v[i] - v[i - 1] - v[i + 1] for i in range(1, 4)]
    need(min(differences) > 0, "mean spacings")
    upper = [P]
    for j in range(1, nodes // 2):
        den = (arb(j) / nodes).tan_pi() * arb(8).sqrt()
        total = sum((x / den).erf() for x in differences)
        upper.append(min(P, int((total * P).upper().ceil().unique_fmpz())))
    upper.extend([0] * (nodes // 2 + 1))
    return upper


def direction_fee(left, t2, nodes):
    if not t2:
        return F(0)
    upper = direction(nodes)
    need(nodes % 512 == 0, "angle grid")
    a = left * (nodes // 512)
    cap = max(upper[i] + 2 * upper[max(i, a - i - 1)] for i in range(nodes // 2))
    return F(sum(SW[t2][:3]) * cap, 24 * P)


def main():
    ctx.prec = 112
    nodes = 16384
    paths()
    rows = json.loads(FILE.read_text())
    last = 0
    top = F(0)
    for a, b, t2, array in rows:
        need(a == last and a < b <= 512 and t2 in SW, "angle coverage")
        w = np.array(array, dtype=np.int64)
        discrete(t2, w)
        value = F(25, 4) * (B / A) - F(t2, 8) + direction_fee(a, t2, nodes)
        for i in range(3):
            value += edgeprice(a, b if i == 0 else 512, w[i], t2)
        print(
            "angle ticks",
            a,
            b,
            "twice intercept",
            t2,
            "upper x 10^8 rounded up",
            -(-value.numerator * P // value.denominator),
        )
        need(value < 6, "six-test three-null bound")
        top = max(top, value)
        last = b
    need(last == 512, "angle endpoint")
    print(
        "PASS",
        len(rows) * 343,
        "labelled price checks, uniform FDR/h below 6. Max rounded up",
        -(-top.numerator * P // top.denominator),
    )


if __name__ == "__main__":
    main()

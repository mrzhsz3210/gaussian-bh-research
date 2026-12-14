"""Mixed configurations of four two-sided Gaussian tests at q=1/20.
All non-null coordinates have fixed normal mean shifts. See folded-four.md.
"""

import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from check_six_three import endpoint
from curves import P, ball, need, quant, table_column
from flint import arb, ctx

H = F(1, 80)
S = 120000
PAIRS = [(0, 1), (1, 2), (0, 2)]
XY = list(combinations_with_replacement(range(1, 5), 2))


def oracle(b):
    return max(
        [F(0)] + [F(j, max(j, t)) for j, t in enumerate(sorted(b), 1) if t <= j + 4 - len(b)]
    )


def discrete(t, w, c):
    need(len(t) == 3 and all(type(v) is int and 0 <= v <= S for v in t), "isolation weights")
    need(w.shape == (3, 4, 4) and c.shape == (3, 4), "prices")
    need(np.max(abs(w)) <= 5 * S and np.max(abs(c)) <= 5 * S, "scale")
    for b in product(range(1, 6), repeat=3):
        bad = [int(v == 1 and (sum(k <= 3 for k in b) > 1 or max(b) < 5)) for v in b]
        base = sum(F(1, v) for v in b if v <= 2)
        charge = sum(int(c[j, v - 1]) for j, v in enumerate(b) if v <= 4)
        charge += sum(
            int(w[z, b[i] - 1, b[j] - 1])
            for z, (i, j) in enumerate(PAIRS)
            if max(b[i], b[j]) <= 4
        )
        need(
            2 * S * (oracle(b) - base) + sum(a * d for a, d in zip(t, bad)) <= 2 * charge,
            "true bins",
        )


@lru_cache(2)
def raw(neg):
    cols = [table_column(H / 2, i, j, neg) for i, j in XY]
    lo, hi = [np.stack(v, axis=1) for v in zip(*cols)]
    return (lo, hi) if neg else (lo[::-1], hi[::-1])


@lru_cache(32)
def panel(neg, l, r):
    lo, hi = raw(neg)
    i, a, b = endpoint(lo, hi, l)
    j, c, d = endpoint(lo, hi, r)
    m = np.vstack((a, lo[i:j], c))
    n = np.vstack((b, hi[i:j], d))
    need(np.all(m <= n) and m.min() >= -P and n.max() <= 5 * P, "panel entries")
    return m, n


def vector(matrix):
    m = np.diff(np.diff(matrix, axis=0, append=0), axis=1, append=0)
    return np.array(
        [m[i - 1, j - 1] + (m[j - 1, i - 1] if i != j else 0) for i, j in XY], dtype=np.int64
    )


def edge(l, r, w, t):
    # Double the coefficient scale for the half-weighted reverse corrections.
    a = vector(w) * 2
    b = a.copy()
    for j in (3, 4):
        b[XY.index((2, j))] += t
        b[XY.index((1, j))] -= 2 * t
    need(5 * P * sum(abs(int(v)) for v in (*a, *b)) < 2**63, "safe angular sums")
    parts = []
    for neg, coeff in ((False, a), (True, b)):
        lo, hi = panel(neg, l, r)
        parts.append(lo @ np.minimum(0, coeff) + hi @ np.maximum(0, coeff))
    return F(int((parts[0] + parts[1]).max()), 2 * S * P)


def signal(left, ts):
    if left == 0:
        return F((1 + H) * sum(ts), 4 * S)
    z1, z2 = [quant(H / 2, j) for j in (1, 2)]
    mean = (2 * (-z1 * z1 / 2).exp() - (-z2 * z2 / 2).exp()) / (
        ball(H / 2) * (2 * arb.pi()).sqrt()
    )
    # Half of the lower angle is pi*left/1024.
    p = (mean / ((arb(left) / 1024).tan_pi() * arb(8).sqrt())).erf()
    need(0 < p < 1, "adverse switch")
    upper = F(int((p * P).upper().ceil().unique_fmpz()), P)
    return (max(ts) + (sum(ts) - max(ts)) * upper + H * sum(ts)) / (4 * S)


def main():
    ctx.prec = 112
    # Two nulls and two arbitrary alternatives. Subtract the singleton terms.
    two = np.zeros((4, 4), dtype=np.int64)
    for i, j in product(range(1, 6), repeat=2):
        v = oracle((i, j)) - sum(F(1, u) for u in (i, j) if u <= 3)
        if max(i, j) == 5:
            need(not v, "inactive pair")
        else:
            need((v * S).denominator == 1, "rational pair scale")
            two[i - 1, j - 1] = int(v * S)
    pair = F(11, 3) + edge(0, 256, two, 0)
    need(pair < 4, "two nulls")
    print("Two true nulls, upper x 10^8 rounded up", -(-pair.numerator * P // pair.denominator))
    rows = json.loads(Path(__file__).with_name("prices-folded.json").read_text())
    last = 0
    top = F(0)
    for l, r, t, prices, costs in rows:
        need(last == l < r <= 256, "distance coverage")
        w = np.array(prices, dtype=np.int64)
        c = np.array(costs, dtype=np.int64).reshape(3, 4)
        discrete(t, w, c)
        value = F(9, 2) + F(int(c.sum()), S) - F(sum(t), 2 * S) + signal(l, t)
        for k, (i, j) in enumerate(PAIRS):
            value += edge(l, r if k == 0 else 256, w[k], t[i] + t[j])
        print(
            "angle ticks",
            l,
            r,
            "upper x 10^8 rounded up",
            -(-value.numerator * P // value.denominator),
        )
        need(value < 4, "three true nulls")
        last = r
        top = max(top, value)
    need(last == 256, "acute endpoint")
    print(
        "PASS mixed two-sided K=4 at 5 percent. Three-null maximum bound x 10^8 rounded up",
        -(-top.numerator * P // top.denominator),
    )
    print("This check does not bound the four-null Simes event.")


if __name__ == "__main__":
    main()

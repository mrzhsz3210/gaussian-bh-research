"""Seven tests at q=1/20 with at most two different true-null p-values.

See two-groups.md. No optimization or sampling. Integers for the BH tables,
rational max-plus recursions for the paths and Arb for Gaussian integrals.
"""

import sys
from fractions import Fraction as F
from itertools import pairwise, product

from flint import arb, ctx

from seven_upper import Bank, cdf, ceil, diffs, real

PAIRS = ((1, 3), (2, 2), (1, 4), (2, 3), (1, 5), (2, 4), (3, 3))
PAIR_BOUND = dict(
    zip(PAIRS, (69341, 69603, 69809, 69841, 69566, 69416, 69025), strict=True)
)
SCALE = 3360
BIN = range(1, 9)
# (s,m), first boundary, steps per unit (0 for the special grid),
# intercept, common denominator, weights by threshold from largest down.
PRICES = [
    ((2, 3), F(6, 5), 0, F(6, 5), 30, [[0, 8, 8], [6, 3, 0], [8, 0, 0]]),
    (
        (1, 2),
        0,
        4,
        F(1, 4),
        24,
        [
            [0, 2, 6, 10, 8, 6, 7, 8, 6, 4, 2],
            [0, 0, 3, 6, 3, 0, 0, 0, 0, 0, 0],
        ],
    ),
    (
        (1, 2),
        0,
        4,
        F(1, 3),
        24,
        [
            [0, 0, 4, 8, 6, 4, 5, 6, 4, 2, 0],
            [0, 0, 3, 6, 3, 0, 0, 0, 0, 0, 0],
        ],
    ),
    (
        (2, 2),
        0,
        3,
        F(1, 3),
        18,
        [
            [0, 0, 3, 6, 9, 12, 9, 8, 9, 6, 3],
            [0, 0, 0, 2, 4, 6, 2, 0, 0, 0, 0],
        ],
    ),
    ((3, 2), 0, 1, F(2, 5), 20, [[0, 8, 16, 12], [0, 2, 7, 0]]),
    ((4, 2), 0, 1, F(2, 5), 15, [[0, 4, 9, 14, 10], [0, 0, 3, 6, 0]]),
]


def oracle(s, m):
    return sum(F(s, r) for r in range(s + 1, s + m + 1))


def tables(a, b):
    m = 7 - a - b
    modes = ["oracle"]
    if (a, b) != (1, 3):
        modes.extend(sorted({a, b}))
    if m == 2:
        modes.append("split")
    d = {key: [[-3 * SCALE] * 8 for _ in BIN] for key in modes}
    count = 0
    for i, j, *signals in product(BIN, repeat=2 + m):
        count += 1
        vals = [i] * a + [j] * b + signals
        order = sorted(vals)
        r = max([0] + [k for k, v in enumerate(order, 1) if v <= k])
        v = a * int(i <= r) + b * int(j <= r)
        f = (SCALE // max(1, r)) * v
        assert r == 0 or (sum(x <= r for x in vals) == r and SCALE % r == 0)
        extra = 0
        if m == 2:
            e, ell = int(signals[0] <= a + 2), int(signals[1] <= a + 1)
            extra = (
                SCALE * a // (a + 2) * (i == a + 2) * (1 - e)
                + SCALE // (b + 1) * (j <= b) * e
            )
            if a == 2:
                assert b == 3
                extra += SCALE // 8 * ((i <= 2) * ell + 2 * (i == 3) * (1 - ell - e))

        def isolated(s, idx, signals=signals):
            cap = (SCALE * s // max(s, idx)) if idx <= s + m else 0
            t = max(
                k for k in range(s, s + m + 1) if s + sum(x <= k for x in signals) >= k
            )
            exact = (SCALE * s // t) * (idx <= t)
            assert exact == direct(s, idx)
            assert exact <= cap
            return cap, exact

        def direct(s, idx, signals=signals):
            small = sorted([idx] * s + signals)
            last = max([0] + [k for k, v0 in enumerate(small, 1) if v0 <= k])
            return SCALE * s // last if idx <= last else 0

        ga, fa = isolated(a, i)
        gb, fb = isolated(b, j)
        for key in modes:
            left, right = ga, gb
            if key == a:
                left = fa
            elif key == b:
                right = fb
            weight = f - left - right + (extra if key == "split" else 0)
            row = d[key][i - 1]
            row[j - 1] = max(row[j - 1], weight)
    for mat in d.values():
        for k in range(8):
            assert max(mat[k][7], mat[7][k]) <= 0
            mat[k][7] = mat[7][k] = 0
    assert count == 8 ** (2 + m)
    print("groups", a, b, "labelled states", count)
    return d


def verify_path(s, m, edges, weights, base):
    states = list(product(range(m + 1), repeat=m))
    rank = {
        state: s
        + max(k for k in range(m + 1) if sum(x >= m + 1 - k for x in state) >= k)
        for state in states
    }
    assert edges[-1] == s + m and len(weights) == m
    assert all(i in edges for i in range(s, s + m + 1))
    assert all(len(row) == len(edges) - 2 and min(row) >= 0 for row in weights)
    worst = -100
    for signs in product((-1, 1), repeat=m):
        prev = {x: F(0) for x in states}
        active = [j for j in range(2) if signs[j] > 0]  # third signal is free
        moves = {
            y: [
                x
                for x in states
                if all((v - u) * z >= 0 for u, v, z in zip(x, y, signs))
            ]
            for y in states
        }
        for t, (lo, hi) in enumerate(pairwise(edges)):
            assert lo < hi
            new = {}
            for y in states:
                r = rank[y]
                gain = (hi - lo) * (F(s, r) * (hi <= r) - (hi <= s))
                new[y] = (
                    gain
                    if not t
                    else gain
                    + max(
                        prev[x]
                        - sum(
                            weights[k][t - 1] for j in active for k in range(x[j], y[j])
                        )
                        for x in moves[y]
                    )
                )
            prev = new
        worst = max(worst, max(prev.values()))
    assert worst <= base, (s, m, worst, base)
    return worst


def area(x):
    if x == 0:
        return arb(0)
    z = arb(2).sqrt() * (real(x) / 70).erfcinv()
    return 140 * (-(z**2) / 2).exp() / (2 * arb.pi()).sqrt()


def up(x):
    return F(ceil(x * 10**12), 10**12)


def prices():
    out = {}
    phi = 1 / (2 * arb.pi()).sqrt()
    for (s, m), start, scale, base, den, rows in PRICES:
        edges = (
            [start, F(2), F(3), F(4), F(5)]
            if not scale
            else [F(k, scale) for k in range((s + m) * scale + 1)]
        )
        assert edges[0] == start and 0 <= start < s
        weights = [[F(v, den) for v in row] for row in rows]
        peak = verify_path(s, m, edges, weights, base)
        mu = [(area(r) - area(l)) / real(r - l) for l, r in pairwise(edges)]
        assert all(x > y for x, y in pairwise(mu))
        slope = up(
            2
            * phi
            * sum(
                sum(real(w) for w in col) * (x - y)
                for col, (x, y) in zip(zip(*weights), pairwise(mu), strict=True)
            )
        )
        out.setdefault((s, m), []).append((base, slope))
        print("path", s, m, "peak", peak, "slope <=", slope)
    for s in range(1, 6):
        slope = up(s * phi * (area(s) / s - area(s + 1) / (s + 1)))
        out[s, 1] = [(F(0), slope)]
    return out


def curve(bank, mat):
    coeff = diffs(mat)
    assert all(j < 8 for i, j in coeff)
    rows = [(v, bank.rectangle(i, j)) for (i, j), v in coeff.items()]
    err = bank.error * sum(abs(v) for v in coeff.values()) / SCALE
    return [sum(c * row[i] for c, row in rows) for i in range(bank.m + 1)], err


def split_costs(bank, step):
    # 2+3 split case. Use the left endpoint for every positive surcharge.
    z = bank.z
    mu3 = area(3) - area(2)
    mu4 = area(4) - area(3)
    lam2, lam3 = area(2) / 2, area(3) / 3
    assert lam2 > lam3 > mu3 > mu4 > 0
    slope = (lam2 - mu3) / 4 + (lam3 - mu3) / 4 + (lam3 - mu4) / 2
    slope /= (2 * arb.pi()).sqrt()
    out = {}
    for k in range(bank.m // 4, bank.m, step):
        t = arb(max(bank.unit, bank.cot[k // 2])) / bank.unit
        extra = slope * t + cdf(-z[3] / t) / 4 + cdf(-z[4] / t) / 2
        out[k] = -F(3, 4) + up(extra)
    return out


def show(label, value):
    print(" ", label, "upper / h in 1e-9", -((-value * 10**9) // 1))


def check(fine):
    ctx.prec = 160 if fine else 100
    costs = prices()
    bank = Bank(fine)
    step = 8
    assert bank.m % (4 * step) == 0 and step % 2 == 0
    unit = SCALE * bank.unit
    split = split_costs(bank, step)
    best = []
    for n in (4, 5, 6):
        val = n + oracle(n, 7 - n)
        show("one group " + str(n), val)
        best.append(val)
    for a, b in PAIRS:
        n = a + b
        m = 7 - n
        d = tables(a, b)
        main = n + oracle(a, m) + oracle(b, m)
        full, err0 = curve(bank, d["oracle"])
        cut = bank.m if (a, b) == (1, 3) else bank.m // 4
        initial = main + F(max(full[: cut + 1]), unit) + err0
        show("oracle", initial)
        assert initial <= F(PAIR_BOUND[a, b], 10000)
        best.append(initial)
        for mode, mat in d.items():
            if mode == "oracle":
                continue
            values, err = curve(bank, mat)
            peak = -100
            for k in range(cut, bank.m, step):
                if mode == "split":
                    base = main + (split[k] if a == 2 else -F(1, 3))
                else:
                    cot = F(bank.cot[k // 2], bank.unit)
                    base = (
                        n
                        + oracle(n - mode, m)
                        + min(b0 + c * cot for b0, c in costs[mode, m])
                    )
                bound = base + F(max(values[k : k + step + 1]), unit) + err
                alt = main + F(max(full[k : k + step + 1]), unit) + err0
                peak = max(peak, min(bound, alt))
            show("split" if mode == "split" else f"weak {mode}", peak)
            assert peak <= F(PAIR_BOUND[a, b], 10000)
            best.append(peak)
    show("overall", max(best))
    assert max(best) < F(69841, 10000)
    print("PASS seven tests at 5 percent with at most two true-null representatives")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))

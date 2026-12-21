"""Seven tests, inter-group correlations <= .01, within >= .9985.

Check every labelled rank configuration without assuming a common branch
for every choice of representatives. See compression.md and separated.md.
"""

import json
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path

import numpy as np
from flint import arb, ctx

from clusters import ALL, SCALE, symmetric, upper_curve
from directions import E as EPS
from families import PATTERNS, overlap
from separated import GROUP_LIMITS, ISO_LIMIT, TILT_LIMIT
from seven_upper import Bank
from turns import adjustment, cap, curve
from two_groups import curve as pair_curve
from two_groups import oracle, prices, split_costs, tables

UNIT = 420 * 10**5
NEAR = F(9985, 10000)
CERT = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf8"))
DOUBLE = (2, 2, 1)


def matrix(row, gap):
    items = [(i, j) for i in range(8) for j in range(i + gap, 8)]
    mat = np.zeros((8, 8), np.int64)
    for x, (i, j) in zip(row, items, strict=True):
        assert isinstance(x, int) and 0 <= x <= 2 * UNIT
        mat[i, j] = mat[j, i] = x
    return mat


def terms(key):
    part = CERT[key]
    p = np.zeros((8, 8), np.int64)
    v = np.zeros_like(p)
    t = np.zeros((8, 8, 8), np.int64)
    pairs = [(i, j) for i in range(7) for j in range(i, 7)]
    for x, (i, j) in zip(part["double"], pairs, strict=True):
        assert isinstance(x, int) and abs(x) <= 2 * UNIT
        p[i, j] = p[j, i] = x
    for x, (i, k) in zip(part["single"], product(range(7), repeat=2), strict=True):
        assert isinstance(x, int) and abs(x) <= 2 * UNIT
        v[i, k] = x
    for x, ((i, j), k) in zip(part["triple"], product(pairs, range(7)), strict=True):
        assert isinstance(x, int) and 0 <= x <= 2 * UNIT
        t[i, j, k] = t[j, i, k] = x
    return p, v, t


def solo(ws):
    """A table for the sum of isolated group contributions."""
    m = 7 - sum(ws)
    labels = np.indices((8,) * (len(ws) + m), dtype=np.int64)
    sig = labels[len(ws) :]
    result = np.zeros_like(labels[0])
    for s, a in zip(ws, labels[: len(ws)], strict=True):
        last = s
        for k in range(s + 1, s + m + 1):
            last = np.where(s + np.sum(sig < k, axis=0) >= k, k, last)
        result += s * (UNIT // last) * (a < last)
    return result


def regular(ws):
    """Keep every lower order signed term from the existing proof."""
    m = 7 - sum(ws)
    r = solo(ws)
    for k in range(2, len(ws) + 1):
        for sub in combinations(range(len(ws)), k):
            values, _ = overlap(tuple(ws[l] for l in sub), m)
            assert np.max(np.abs(values)) <= 20 * 420
            shape = tuple(8 if l in sub else 1 for l in range(len(ws) + m))
            r += np.pad(values, ((0, 1),) * k).reshape(shape) * (UNIT // 420)
    return r


def orientation():
    """G + D + J + J', without the old pair/triple corrections."""
    ans = np.zeros((8,) * 5, np.int64)
    for i, j, k, a, b in product(range(1, 9), repeat=5):
        score = 210 * sum(int(x <= 2) + int(x <= 4) for x in (i, j)) + 420 * (k == 1)
        score += adjustment(i, j, k, a, b) + cap(i, j, k, a, b) + cap(j, i, k, b, a)
        ans[i - 1, j - 1, k - 1, a - 1, b - 1] = score * (UNIT // 420)
    return np.minimum(ans, ans.swapaxes(3, 4))


def double_table(bank):
    choices, bounds = [], []
    for key, values in (("isolated", solo(DOUBLE)), ("oriented", orientation())):
        p, v, t = terms(key)
        extra = p[:, :, None] + v[:, None, :] + v[None, :, :] + t
        choices.append(values + extra[..., None, None])

        def above(mat, eps, positive=False):
            return curve(bank, mat.tolist(), eps, positive) * F(420, UNIT)

        both = above(p, EPS)
        one = above(v, EPS)
        mass = F(int(t.sum()), UNIT * 140**2)
        wide = F(1491, 1000) * mass
        if key == "isolated":
            bounds.append(ISO_LIMIT + both + 2 * one + wide)
        else:
            neg = above(p, F(0)) + 2 * above(v, F(0)) + mass
            pos = (
                max(
                    above(p, EPS, True) + 2 * one,
                    both + one + above(v, EPS, True),
                )
                + wide
            )
            bounds.extend([7 + F(9, 10000) + neg, 7 + TILT_LIMIT + pos])
    print("two doublets, before within-group charges", *map(show, bounds))
    return np.minimum(*choices), max(bounds)


def labelled(ws, M, prices):
    """Representatives are averaged separately in every original outcome."""
    n = sum(ws)
    groups = []
    for i, s in enumerate(ws):
        start = sum(ws[:i])
        groups.append(range(start, start + s))
    parts = [list(combinations(g, 2)) for g in groups if len(g) > 1]
    den = lcm(prod(ws), *(len(p) for p in parts))
    assert den <= 180 and np.max(np.abs(M)) <= 100 * UNIT
    assert len(parts) <= 3 and den * 106 * UNIT < 2**63
    batch = 8**5
    count = 0
    for start in range(0, 8**7, batch):
        rows = np.arange(start, start + batch, dtype=np.int64)
        x = [(rows >> (3 * j)) & 7 for j in range(7)]
        fp = np.zeros_like(rows)
        for r in range(1, 8):
            v = sum((a < r).astype(np.int64) for a in x[:n])
            feasible = v + sum((a < r).astype(np.int64) for a in x[n:]) >= r
            fp[feasible] = v[feasible] * (UNIT // r)
        assert np.all((fp >= 0) & (fp <= UNIT))
        rhs = sum(
            M[tuple(x[j] for j in reps) + tuple(x[n:])] for reps in product(*groups)
        )
        rhs *= den // prod(ws)
        for pairs, Q in zip(parts, prices, strict=True):
            rhs += sum(Q[x[i], x[j]] for i, j in pairs) * (den // len(pairs))
        assert np.all(rhs >= fp * den)
        count += len(rows)
    return count


def show(v):
    return -((-v * 10**9) // 1)


def two_clusters(bank):
    # For 1+4 and 2+3, retain only angles compatible with the cross bound.
    # The remaining two-cluster cases are already below q by clusters.py.
    fees = prices()
    step = 8
    left = bank.m * 49 // (100 * step) * step
    assert (arb(left) / bank.m).cos_pi() > arb(1) / 100
    assert left >= bank.m // 4 and bank.m % (4 * step) == 0
    split = split_costs(bank, step)
    unit = SCALE * bank.unit
    for a, b in [(1, 4), (2, 3)]:
        d = tables(a, b)
        main = 5 + oracle(a, 2) + oracle(b, 2)
        full, err0 = pair_curve(bank, d["oracle"])
        bound = F(-100)
        for mode, mat in d.items():
            if mode == "oracle":
                continue
            values, err = pair_curve(bank, mat)
            for k in range(left, bank.m, step):
                if mode == "split":
                    base = main + (split[k] if a == 2 else -F(1, 3))
                else:
                    cot = F(bank.cot[k // 2], bank.unit)
                    base = (
                        5
                        + oracle(5 - mode, 2)
                        + min(
                            intercept + slope * cot
                            for intercept, slope in fees[mode, 2]
                        )
                    )
                block = slice(k, k + step + 1)
                bound = max(
                    bound,
                    min(
                        base + F(max(values[block]), unit) + err,
                        main + F(max(full[block]), unit) + err0,
                    ),
                )
        add = sum(
            upper_curve(bank, symmetric(t, 2), SCALE, NEAR) for t in ALL[f"{a}{b}"]
        )
        print(
            "two clusters",
            a,
            b,
            "base, within and total / h in 1e-9",
            show(bound),
            show(add),
            show(bound + add),
        )
        assert bound + add < 7


def check(fine):
    ctx.prec = 160 if fine else 100
    bank = Bank(fine)
    assert EPS == F(1, 100) and 2 * NEAR**2 - 1 > EPS
    two_clusters(bank)
    total, peak = 0, F(0)
    for ws in PATTERNS + [DOUBLE]:
        key = "".join(map(str, ws))
        prices = [matrix(row, 2) for row in CERT[key]]
        if ws == DOUBLE:
            M, base = double_table(bank)
        else:
            M, base = regular(ws), F(GROUP_LIMITS[ws], 10**6)
        total += labelled(ws, M, prices)
        extra = sum(upper_curve(bank, Q.tolist(), UNIT, NEAR) for Q in prices)
        val = base + extra
        print("groups", key, "within and total / h in 1e-9", show(extra), show(val))
        if ws != DOUBLE:
            assert val < 7
        peak = max(peak, val)
    assert total == 10 * 8**7
    print("labelled inequalities", total, "largest total / h in 1e-9", show(peak))
    assert peak < F(7017877, 1000000)
    print("PASS seven at 5 percent, within .9985 and between .01")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions, optionally --fine.")
    check(bool(sys.argv[1:]))

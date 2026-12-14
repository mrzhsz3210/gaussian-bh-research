"""Uniform four-null certificate in the five-test problem.

This route matches C(5,5) for true pairs and a short list of C(r,t)
for the decision bit. It covers positive levels down to the limit h=0.
The fixed-level replay in check_five.py uses a different integral enclosure.
"""

import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, pairwise
from pathlib import Path

import numpy as np
from check_five import REGIONS, UNIT, discrete, unpack
from curves import P, interp, levels, monotone_grid, need, table_column
from five_boxes import XY, ceil, inner
from flint import arb, ctx

DATA = Path(__file__).with_name("prices-five-range.json")
END = F(2007, 200000)
INF = 101
N = 4000
SQUARE_PARTS = 10000
LIMIT = 5 * UNIT


@lru_cache(48)
def positive_edges(h):
    """Positive-correlation tables matched at the large square C(5,5)."""
    n = SQUARE_PARTS
    need(5 * P % n == 0, "square grid")
    grid = np.arange(n + 1, dtype=np.int64) * (5 * P // n)
    vals = [table_column(h, i, j, limit=5) for i, j in XY]
    low, high = [np.stack(t, axis=1) for t in zip(*vals)]
    low = np.vstack((np.minimum(0, low[0]), low))
    start = np.zeros(len(vals), dtype=np.int64) if h else high[0]
    high = np.vstack((np.minimum(start, high[0]), high))
    lo = np.column_stack([interp(high[:, -1], low[:, i], grid, False) for i in range(15)])
    hi = np.column_stack([interp(low[:, -1], high[:, i], grid, True) for i in range(15)])
    lo[:, -1] = grid
    hi[:, -1] = grid
    return np.maximum(lo, 0), np.minimum(hi, 5 * P)


@lru_cache(48)
def negative_edges(h):
    if h == 0:
        zero = np.zeros((len(levels()) + 1, 15), dtype=np.int64)
        return zero, zero
    return tuple(
        np.stack(col, axis=1)
        for col in zip(*(table_column(h, i, j, True, limit=5) for i, j in XY))
    )


@lru_cache(24)
def edges(l, r, u, v):
    # Only retain match intervals compatible with the distance in C(1,1).
    mi = (100 - v) * (P // 100)
    ma = (100 - u) * (P // 100)
    lo = positive_edges(r)[0][:-1]
    hi = positive_edges(l)[1][1:]
    sel = (lo[:, 0] <= ma) & (hi[:, 0] >= mi)
    need(np.all(hi >= lo) and np.any(sel), "edge monotonicity")
    result = [(lo[sel], hi[sel])]
    if v == 100:
        low, high = negative_edges(l)[0][:-1], negative_edges(r)[1][1:]
        if l > F(1, 10**8):
            scale = r / l
            need(int(abs(low).max()) * scale.numerator < 2**63, "edge rescaling")
            low = np.maximum(0, (low * scale.numerator) // scale.denominator)
        # A negative price maximum can move up to zero on rescaling by h/r.
        # The zero vector is harmless on the unscaled branch, too.
        zero = np.zeros((1, 15), dtype=np.int64)
        result.append((np.vstack((low, zero)), np.vstack((high, zero))))
    else:
        need(u <= v and r < F(100 - v, 100), "negative edges excluded")
    return result


@lru_cache(480)
def bit_nodes(h, t, k):
    if t == INF:
        need(k == 5, "final cut reference")
        x = (np.arange(N + 1, dtype=np.int64) * (P // N))[:, None] * np.arange(
            1, 6, dtype=np.int64
        )
        return x, x
    return monotone_grid(h, t, N, k, 5)


def bit_support(l, r, a, b):
    k = min(5, max(1, int((a + b + 1) // 2)))
    i = min(N - 1, int(N * l * a))
    j = min(N, ceil(N * b / k))
    need(0 <= i < j <= N and 0 <= a < b <= INF, "cut range")
    p, q = bit_nodes(l, a, k)
    s, t = bit_nodes(r, b, k)
    lo = np.column_stack((s[i:j, :k], p[i:j, k:]))
    hi = np.column_stack((q[i + 1 : j + 1, :k], t[i + 1 : j + 1, k:]))
    need(np.all(hi >= lo), "cut direction")
    cap = P if b == INF else min(P, ceil(P * r * b / (1 - 5 * r)))
    sur = ceil(P * min(b, 20))
    neg = (
        np.maximum(
            0, np.arange(1, 6, dtype=np.int64)[None, :] - np.arange(6, dtype=np.int64)[:, None]
        )
        * cap
    )
    return [(lo, hi), (neg, neg)], sur


def cost(name, l, r, ts, packed):
    constant, terms, fees = packed
    tag, rank, ranges = REGIONS[name]
    total = constant * P
    for i, j in combinations(range(4), 2):
        which = int(i >= tag) + int(j >= tag) if tag else 0
        bounds = []
        for branch, box in enumerate(edges(l, r, *ranges[which])):
            m = terms[i, j][branch] + terms[j, i][branch]
            w = np.array(
                [m[u - 1, v - 1] + (m[v - 1, u - 1] if u != v else 0) for u, v in XY],
                dtype=np.int64,
            )
            bounds.append(inner(w, box))
        total += max(bounds)
    if rank:
        maximum = [None] * 4
        for a, b in pairwise(ts):
            branches, sur = bit_support(l, r, a, b)
            for i in range(4):
                val = max(inner(terms[i, 4][k].ravel(), box) for k, box in enumerate(branches))
                val += sur * fees[i]
                if maximum[i] is None or val > maximum[i]:
                    maximum[i] = val
        total += sum(maximum)
    need(type(total) is int, "total")
    return total


def parse(data):
    groups = data["witnesses"]
    cuts = [list(map(F, vec)) for vec in data["cuts"]]
    checked = {}
    rows = []
    for name, left, right, q, w in data["boxes"]:
        tag, rank, intervals = REGIONS[name]
        l, r = F(left), F(right)
        need(0 <= l < r <= END, "level")
        need(
            type(q) is int and 0 <= q < len(cuts) and type(w) is int and 0 <= w < len(groups),
            "reference",
        )
        ts = cuts[q]
        if rank:
            need(2 <= len(ts) and ts == sorted(set(ts)) and 0 <= ts[0] < ts[-1] <= INF, "cuts")
            need(all(t < 100 or t == INF for t in ts), "infinite endpoint marker")
        else:
            need(ts == [0], "no decision")
        if w not in checked:
            fixed = {
                "case": name,
                "edges": intervals,
                "cut": [0, 100 if rank else 0],
                "prices": groups[w],
            }
            c, m = discrete(fixed)
            fees = [a[3] for a in unpack(fixed)[-1]]
            checked[w] = (name, (c, m, fees))
        need(name == checked[w][0], "witness for another case")
        rows.append((name, l, r, ts, checked[w][1]))
    need(len(checked) == len(groups), "unreferenced prices")
    return rows


def coverage(rows):
    for name, (_, rank, _) in REGIONS.items():
        boxes = [(l, r, t[0], t[-1]) for n, l, r, t, w in rows if n == name]
        boundaries = {F(0), END}
        for a, b, _, _ in boxes:
            boundaries.update([a, b])
        for l, r in pairwise(sorted(boundaries)):
            active = sorted((a, b) for i, j, a, b in boxes if i <= l and r <= j)
            need(bool(active), "empty level band")
            last = F(0)
            for a, b in active:
                need(a <= last, "cut gap")
                last = max(last, b)
            need(last == (INF if rank else 0), "uncovered cut tail")


def main(quick=False, bits=96):
    ctx.prec = bits
    need(
        5 * (arb(2325) / 1000 / arb(2).sqrt()).erfc() / 2 > arb(2007) / 40000,
        "three-null endpoint",
    )
    data = json.loads(DATA.read_text("utf-8"))
    rows = parse(data)
    coverage(rows)
    print(
        "PASS complete levels and cuts, boxes",
        len(rows),
        "price sets",
        len(data["witnesses"]),
        flush=True,
    )
    print("PASS", len(data["witnesses"]) * 6**5, "labelled states with all elementary moves")
    if quick:
        print("Continuous bounds skipped.")
        return
    values = {name: [] for name in REGIONS}
    for item in sorted(rows, key=lambda v: (v[1], v[2], v[3][0], v[0])):
        value = cost(*item)
        need(value < LIMIT, ("gap", item[:4], value))
        values[item[0]].append(value)
    for name, top in values.items():
        print(
            name,
            "boxes",
            len(top),
            "upper numerator",
            max(top),
            "gap",
            LIMIT - max(top),
            flush=True,
        )
    print("PASS FDR/h < 5 up to q=2007/40000. Target", LIMIT, "units of 1/", UNIT)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--quick", action="store_true")
    main(quick=cli.parse_args().quick)

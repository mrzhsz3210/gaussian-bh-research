"""Check one-sided K=4 prices without running a linear-programming solver.
All projected upper bounds are sums of integers. Rectangle enclosures are
computed in curves.py and proof4data.py. See four.md for the comparison proof.
"""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from pathlib import Path

import numpy as np
from flint import arb, ctx
from proof4data import GEO, INF, PAIRS, P, S, alt_blocks, need, penalty, true_blocks

DATA = Path(__file__).with_name("prices.json")
STATES = np.array(list(product(range(5), repeat=4)), dtype=np.int64)
COST = []
for cells in STATES.tolist():
    last = max([0] + [j for j in range(1, 5) if sum(z < j for z in cells) >= j])
    COST.append(S * sum(z < last for z in cells[:3]) // max(last, 1))
COST = np.array(COST, dtype=np.int64)
ACTIVE = (STATES[:, :3] < 4).sum(axis=1)
UNIT = S * P
LIMIT = 15 * UNIT // 4


def decode(row):
    name = row["case"]
    need(name in GEO, "geometry")
    hs = list(map(F, row["hs"]))
    ts = list(map(F, row["ts"]))
    mu = F(row["mu"])
    need(len(hs) > 1 and hs == sorted(set(hs)) and 0 <= hs[0] < hs[-1] <= F(1, 40), "h cells")
    need(len(ts) >= 1 and ts == sorted(set(ts)) and 0 <= ts[0] <= ts[-1] <= INF, "t nodes")
    need(all(t <= 40 or t == INF for t in ts), "last bin convention")
    if name == "A":
        need(ts == [0], "unused decision")
    else:
        need(len(ts) > 1 and ts[0] < ts[-1], "t cells")
    need(0 <= mu <= 1 and (mu * S).denominator == 1, "joint price scale")
    if mu:
        need(name == "X" and 1 <= ts[0] <= 4, "joint bound")
    p = row["prices"]
    need(len(p) == (1 if name == "B" else 2), "number of roles")
    full = []
    for a, w, u, v in p:
        vals = [*a, *[z for r in w for z in r], *u, v]
        need(
            all(type(t) is int and abs(t) <= 10 * S for t in vals) and v >= 0, "integer prices"
        )
        a = np.array(a, dtype=np.int64)
        w = np.array(w, dtype=np.int64)
        u = np.reshape(np.array(u, dtype=np.int64), (3, 5, 5, 2))
        need(a.shape == (4,) and w.shape == (4, 9), "anchor prices")
        if name == "A":
            need(v == 0 and np.all(w[:, 8] == 0) and np.all(u[..., 0] == u[..., 1]), "unused")
        full.append((a, w, u, v))
    roles = [full[0], full[0], full[-1]]
    return name, hs, ts, mu, roles


def prices(row):
    name, hs, ts, mu, roles = decode(row)
    rank = GEO[name][-1]
    alt = STATES[:, 3]
    bit = (alt >= rank).astype(np.int64) if rank else np.zeros_like(alt)
    rhs = np.zeros_like(alt)
    terms = {}
    constant = 0
    for i, (a, w, u, v) in enumerate(roles):
        constant += int(a.sum())
        other = [j for j in range(3) if j != i]
        x, y = STATES[:, other].T
        bi = STATES[:, i]
        k = np.minimum(3, bi)
        # Telescoping potential U_{k-1} - U_k, padded by zero endpoints.
        up = np.pad(u, ((1, 1), (0, 0), (0, 0), (0, 0)))
        tmp = a[k] + w[k, 8] * bit + up[k, x, y, bit] - up[k + 1, x, y, bit]
        for side, j in enumerate(other):
            lab = STATES[:, j]
            for b in range(4):
                tmp += w[k, 4 * side + b] * (lab <= b)
            drop = -np.diff(u, axis=1 + side)
            need(drop.min() >= 0, "reverse move on a true bin")
            B = drop.max(axis=(2 if side == 0 else 1, 3))
            terms[i, j] = slopes(w[:, 4 * side : 4 * side + 4], B)
        rhs += tmp * (bi < 4) + v * bit * (ACTIVE > 0)
        if rank:
            drop = u[..., 1] - u[..., 0]
            need(drop.min() >= 0, "reverse move on the signal")
            B = drop.max(axis=(1, 2)).reshape(3, 1)
            terms[i, 3] = slopes(w[:, 8:9], B)
    target = COST.copy()
    if name == "X":
        z = STATES[:, 2]
        target -= (S // 2) * (alt >= 2) * ((z == 0).astype(np.int64) - (z == 1))
        target += int(S * mu) * (alt >= 3) * (z == 0)
    bad = target - rhs
    need(np.all(bad[ACTIVE == 0] <= 0), "inactive cells")
    need(np.all(bad <= 0), "pointwise score on the 625 cells")
    return constant, terms


def slopes(w, d):
    # Translate coefficients on c_k and c_{k+1}-c_k into cumulative tables.
    rev = np.pad(d, ((1, 0), (0, 0))) - np.pad(d, ((0, 1), (0, 0)))
    return [a - np.pad(a[1:], ((0, 1), (0, 0))) for a in (w, w + rev)]


def support(box, weights):
    lo, hi = box
    need(np.all(hi >= lo) and lo.min() >= -P and hi.max() <= 5 * P, "rectangle scale")
    need(5 * P * sum(abs(int(w)) for w in weights) < 2**63, "safe dot product")
    return int((hi @ np.maximum(0, weights) + lo @ np.minimum(0, weights)).max())


def symmetric(a):
    return np.array(
        [a[i - 1, j - 1] + (a[j - 1, i - 1] if i != j else 0) for i, j in PAIRS], dtype=np.int64
    )


def cost(row):
    constant, terms = prices(row)
    name, hs, ts, mu, roles = decode(row)
    a, b, c, d, rank = GEO[name]
    value = constant * P
    # Each unordered pair uses both directions of the same bivariate table.
    for i, j in combinations(range(3), 2):
        edge = [symmetric(x + y) for x, y in zip(terms[i, j], terms[j, i])]
        u, v = (a, b) if (i, j) == (0, 1) else (c, d)
        values = []
        for left, right in pairwise(hs):
            pos, neg = true_blocks(left, right, u, v)
            values.append(support(pos, edge[0]))
            if neg is not None:
                values.append(support(neg, edge[1]))
        value += max(values)
    if rank:
        vals = [[] for _ in range(3)]
        suffix = np.maximum(
            0, np.arange(1, 5, dtype=np.int64)[None, :] - np.arange(5, dtype=np.int64)[:, None]
        )
        for lo, hi in pairwise(hs):
            for u, v in pairwise(ts):
                low, high, cap, sur = alt_blocks(lo, hi, u, v)
                need(0 <= cap <= P and 0 <= sur <= 12 * P, "signal caps")
                rev = suffix * cap
                for i in range(3):
                    plus, minus = [s.flatten() for s in terms[i, 3]]
                    mx = max(support((low, high), plus), support((rev, rev), minus))
                    vals[i].append(mx + roles[i][3] * sur)
        value += sum(map(max, vals))
    if name == "X":
        value += S * penalty(hs[0], hs[-1], ts[0], mu)
    need(type(value) is int, "total cost")
    return value


def coverage(rows):
    # All boxes are closed. A sweep through open slices also covers every edge.
    boxes = {name: [] for name in GEO}
    for row in rows:
        name, h, t, mu, _ = decode(row)
        boxes[name].append((h[0], h[-1], t[0], t[-1]))
    for name, items in boxes.items():
        endpoints = sorted({F(0), F(1, 40), *({x for a, b, c, d in items for x in (a, b)})})
        for lo, hi in pairwise(endpoints):
            active = sorted((c, d) for a, b, c, d in items if a <= lo and hi <= b)
            need(active and active[0][0] == 0, "start of t coverage")
            last = F(0)
            for a, b in active:
                need(a <= last, "t gap")
                last = max(last, b)
            need(last == (0 if name == "A" else 3 if name == "F" else INF), f"end of {name}")


def constants():
    # The maximum of B_w(1,3) - B_w(2,3)/2 is attained at this w.
    w = (arb(9) / 2).log().sqrt()

    def B(i):
        v = (arb(3) / i).log() / w
        return (
            i * ((w / 2 - v) / arb(2).sqrt()).erfc() + 3 * ((w / 2 + v) / arb(2).sqrt()).erfc()
        ) / 2

    need(B(1) - B(2) / 2 < arb(161) / 1000, "joint price without penalty")
    need(S % 12 == 0 and P % 1000 == 0, "discrete scale")


def run(path=DATA, quick=False, bits=96):
    ctx.prec = bits
    constants()
    rows = json.loads(Path(path).read_text("utf-8"))
    coverage(rows)
    print(
        "PASS closed h and signal-cut coverage, all eight regions, rows", len(rows), flush=True
    )
    if quick:
        for row in rows:
            prices(row)
        print(
            "PASS elementary moves and",
            5**4 * len(rows),
            "labelled cells. Continuous prices skipped.",
        )
        return
    for name in GEO:
        group = [r for r in rows if r["case"] == name]
        best = 0
        for row in group:
            value = cost(row)
            need(value < LIMIT, f"price in {name} must be strictly below target")
            best = max(best, value)
        print(
            name, "rows", len(group), "upper numerator", best, "gap", LIMIT - best, flush=True
        )
    print("PASS all rows, strict target", LIMIT, "units of 1/", UNIT, "for FDR/h")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--quick", action="store_true")
    args = cli.parse_args()
    run(quick=args.quick)

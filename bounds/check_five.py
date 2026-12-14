"""Four true nulls among five one-sided tests at level 1/20.
Read integer witnesses, check every labelled bin decision, and enclose the
associated bivariate prices. No optimizer is used here.
"""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from pathlib import Path

import numpy as np
from five_boxes import P, mesh, need, node_bound, true_bound
from flint import ctx

S = 6000000
UNIT = S * P
LIMIT = UNIT * 4995 // 1000
ROOT = Path(__file__).resolve().parent
DATA = ROOT / "prices-five.json"
# Each edge interval is expressed in hundredths of the first-bin distance.
REGIONS = {
    "A": (0, 0, [(0, 62)]),
    "B": (0, 2, [(52, 100)]),
    "C": (2, 2, [(14, 22), (14, 100), (14, 100)]),
    "D": (2, 2, [(22, 32), (22, 100), (22, 100)]),
    "E": (2, 2, [(32, 42), (32, 100), (32, 100)]),
    "F": (2, 2, [(42, 52), (42, 100), (42, 100)]),
    "G": (3, 2, [(0, 45), (17, 100)]),
    "H": (2, 3, [(0, 14), (31, 100), (0, 37)]),
    "N": (2, 3, [(0, 14), (31, 100), (31, 60)]),
    "P": (2, 2, [(0, 14), (31, 100), (60, 100)]),
}
CELLS = np.array(list(product(range(6), repeat=5)), dtype=np.int64)
RANKS = np.zeros(len(CELLS), dtype=np.int64)
for j in range(1, 6):
    RANKS[((CELLS < j).sum(axis=1) >= j)] = j
FDP = S * (CELLS[:, :4] < RANKS[:, None]).sum(axis=1) // np.maximum(RANKS, 1)
ACTIVE = (CELLS[:, :4] < 5).sum(axis=1)


def unpack(row):
    name = row["case"]
    tag, rank, ranges = REGIONS[name]
    a, b = map(F, row["cut"])
    need((rank and 0 <= a < b <= 100) or (not rank and a == b == 0), "cut")
    boxes = row["edges"]
    need(len(boxes) == len(ranges), "edge classes")
    for (l, r), (u, v) in zip(boxes, ranges):
        need(type(l) is int and type(r) is int and u <= l < r <= v, "subdivision")
    raw = row["prices"]
    need(len(raw) == 1 + int(tag > 0), "role count")
    roles = []
    for c, w, u, v in raw:
        values = [*c, *[s for line in w for s in line], *u, v]
        need(
            all(type(s) is int and abs(s) <= 10 * S for s in values) and v >= 0,
            "integer prices",
        )
        c = np.array(c, dtype=np.int64)
        w = np.array(w, dtype=np.int64)
        u = np.array(u, dtype=np.int64).reshape(4, 6, 6, 6, 2)
        need(c.shape == (5,) and w.shape == (5, 16), "price dimensions")
        if not rank:
            need(
                v == 0 and np.all(w[:, 15] == 0) and np.all(u[..., 0] == u[..., 1]),
                "unused bit",
            )
        roles.append((c, w, u, v))
    return tag, rank, boxes, a, b, [roles[int(bool(tag) and i >= tag)] for i in range(4)]


def coefficients(w, drop):
    # Signed pair prices on each cumulative table, using first differences.
    pad = np.zeros_like(w[:1])
    neg = w + np.vstack((pad, drop)) - np.vstack((drop, pad))
    return tuple(m - np.vstack((m[1:], pad)) for m in (w, neg))


def discrete(row):
    tag, rank, boxes, a, b, prices = unpack(row)
    D = (CELLS[:, 4] >= rank).astype(np.int64) if rank else np.zeros(len(CELLS), dtype=np.int64)
    rhs = np.zeros_like(D)
    constant = 0
    slopes = {}
    for i, (c, W, U, v) in enumerate(prices):
        others = [j for j in range(4) if j != i]
        labels = CELLS[:, i]
        k = np.minimum(labels, 4)
        x, y, z = CELLS[:, others].T
        constant += int(c.sum())
        pot = np.pad(U, ((1, 1), (0, 0), (0, 0), (0, 0), (0, 0)))
        score = c[k] + W[k, 15] * D + pot[k, x, y, z, D] - pot[k + 1, x, y, z, D]
        for r, j in enumerate(others):
            block = W[:, 5 * r : 5 * r + 5]
            for cut in range(5):
                score += block[k, cut] * (CELLS[:, j] <= cut)
            moves = -np.diff(U, axis=r + 1)
            need(moves.min() >= 0, "bin moves")
            drop = moves.max(axis=tuple(a for a in range(1, 5) if a != r + 1))
            slopes[i, j] = coefficients(block, drop)
        rhs += score * (labels < 5) + v * D * (ACTIVE > 0)
        if rank:
            moves = U[..., 1] - U[..., 0]
            need(moves.min() >= 0, "signal moves")
            slopes[i, 4] = coefficients(W[:, 15:], moves.max(axis=(1, 2, 3)).reshape(4, 1))
    need(np.all(rhs[ACTIVE == 0] >= FDP[ACTIVE == 0]), "inactive")
    need(np.all(rhs >= FDP), "labelled FDP")
    return constant, slopes


def prepare(row):
    total, terms = discrete(row)
    total *= P
    tag, rank, edges, a, b, prices = unpack(row)
    for i, j in combinations(range(4), 2):
        which = int(i >= tag) + int(j >= tag) if tag else 0
        left, right = edges[which]
        xy = [x + y for x, y in zip(terms[i, j], terms[j, i])]
        total += true_bound(xy, left, right)
    work = []
    if rank:
        for i in range(4):
            work.append((terms[i, 4], prices[i][3]))
    return total, work, a, b


def coverage(rows):
    def sweep(rects, domains):
        need(bool(rects), "empty slice")
        if not domains:
            return
        a, b = domains[0]
        points = sorted({a, b, *[x for rect in rects for x in rect[0]]})
        for l, r in pairwise(points):
            next_rects = [rect[1:] for rect in rects if rect[0][0] <= l and r <= rect[0][1]]
            sweep(next_rects, domains[1:])

    for name, (tag, rank, edges) in REGIONS.items():
        boxes = []
        for row in rows:
            if row["case"] != name:
                continue
            t = tuple(map(F, row["cut"]))
            boxes.append(row["edges"] + ([t] if rank else []))
        sweep(boxes, edges + ([(F(0), F(100))] if rank else []))


def batch(rows, tol):
    # Sweep along the cut once, sharing the angular tables among all active rows.
    items = [prepare(r) for r in rows]
    ends = sorted({F(0), F(20), F(100), *[x for c, w, a, b in items for x in (a, b)]})
    tops = [[None] * len(w) for c, w, a, b in items]
    count = 0
    for l, r in pairwise(ends):
        tasks = [
            (i, j, terms, v)
            for i, (c, w, a, b) in enumerate(items)
            if a <= l and r <= b
            for j, (terms, v) in enumerate(w)
        ]
        need(bool(tasks), "cut sweep")
        last = [node_bound(terms, v, l) for i, j, terms, v in tasks]
        for left, right, e in mesh(l, r, tol):
            count += 1
            for k, (i, j, terms, v) in enumerate(tasks):
                now = node_bound(terms, v, right)
                for sign in (0, 1):
                    pad = sum(abs(int(w)) * u for w, u in zip(terms[sign].ravel(), e[sign]))
                    cap = max(last[k][sign], now[sign]) + pad
                    old = tops[i][j]
                    if old is None or old < cap:
                        tops[i][j] = cap
                last[k] = now
    print("Certified cut intervals", count, "tolerance units", tol)
    return [c + sum(caps) for (c, w, a, b), caps in zip(items, tops)]


def main(quick=False, bits=112, tol=6000):
    ctx.prec = bits
    rows = json.loads(DATA.read_text("utf-8"))
    coverage(rows)
    print("PASS box coverage, regions", len(REGIONS), "rows", len(rows), flush=True)
    if quick:
        for row in rows:
            discrete(row)
        print(
            "PASS",
            len(rows) * 6**5,
            "labelled cells and elementary moves. Continuous prices skipped.",
        )
        return
    results = batch(rows, tol)
    for group in REGIONS:
        take = [v for r, v in zip(rows, results) if r["case"] == group]
        print(
            group,
            "rows",
            len(take),
            "upper numerator",
            max(take),
            "gap",
            LIMIT - max(take),
            flush=True,
        )
    need(all(type(v) is int and v < LIMIT for v in results), "mixed threshold")
    print(
        "PASS",
        len(rows) * 6**5,
        "cells. Strict target",
        LIMIT,
        "in units of 1/",
        UNIT,
        "for FDR/h",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--quick", action="store_true")
    main(quick=cli.parse_args().quick)

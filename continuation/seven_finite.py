"""Integer part of the seven-test bound. Run without -O.

No solver or probability tables are used. Labels are one-based.
The complete argument, including the transfers, is in seven.md.
"""

import json
from itertools import pairwise, product
from pathlib import Path

GRID = 7680
DEN = 10**7
SCALE = 420 * DEN
BIN = range(1, 9)
ALLOWED = {0: (0, 1), 2: (5, 9), 3: (7, 10)}


def read():
    return json.loads(
        Path(__file__).with_name("aligned.json").read_text(encoding="utf8")
    )


def fdp(i, j, k, a, b):
    labels = [i, i, j, j, k, a, b]
    for r in range(7, 0, -1):
        if sum(x <= r for x in labels) >= r:
            return (420 // r) * sum(x <= r for x in labels[:5])
    return 0


def adjustment(i, j, k, a, b):
    if min(i, j) <= 5:
        return 0
    r = 3 if max(a, b) <= 3 else (2 if min(a, b) <= 2 else 1)
    return int(k <= r) * (420 // r) - 420 * int(k == 1)


def transfer(i, j, b):
    return int(j == 8 and b <= 3) * (70 * int(i == 3) - 35 * int(i <= 2))


def delay(i, j, k, a, b):
    # One oriented term of the samplewise delay inequality, before averaging.
    if i == 2 and j == 8 and b <= 3 and k > 4:
        return -140
    if i not in (3, 4) or a <= 4:
        return 0
    if j < 8 or k <= 5:
        return 84
    return 70 if i == 3 and b <= 3 else -210


def truth_tables():
    tables = {}
    tested = 0
    for i, j, k in product(BIN, repeat=3):
        upper = fdp(i, j, k, 8 if i <= 2 else 4, 8 if j <= 2 else 4)
        upper += 280 * int(5 < i <= 7 and 5 < j <= 7 and k == 1)
        best = {s: -10000 for s in (1, 5, 7, 9, 10)}
        for a, b in product(BIN, repeat=2):
            raw = fdp(i, j, k, a, b) - adjustment(i, j, k, a, b)
            short_a, short_b = i <= 4 or a <= 4, j <= 4 or b <= 4
            late_a, late_b = i > 4 or a > 4, j > 4 or b > 4
            assert (short_a or late_a) and (short_b or late_b)
            if short_a and short_b:
                assert raw <= upper + delay(i, j, k, a, b) + delay(j, i, k, b, a)
                best[1] = max(best[1], raw)
            if late_a and short_b:
                best[5] = max(best[5], raw)
                best[9] = max(best[9], raw - transfer(i, j, b))
            if late_a and late_b:
                best[7] = max(best[7], raw)
                best[10] = max(best[10], raw - transfer(j, i, a))
            tested += 1
        best[0] = upper
        assert min(best.values()) > -10000
        base = 210 * sum(int(x <= 2) + int(x <= 4) for x in (i, j)) + 420 * int(k == 1)
        tables[i - 1, j - 1, k - 1] = {s: v - base for s, v in best.items()}
    assert tested == 8**5
    print("PASS rank and delay checks on", tested, "labelled states")
    return tables


def boxes(records):
    # All endpoints of the supplied cells are mesh integers. Check even
    # infeasible elementary boxes unless a strict triangle is impossible.
    nodes = {0, GRID}
    grouped = {s: [] for s in ALLOWED}
    for rec in records:
        assert rec["case"] in ALLOWED and len(rec["box"]) == 3
        for ell, r in rec["box"]:
            assert type(ell) is int and type(r) is int and 0 <= ell < r <= GRID
            nodes.update((ell, r))
        a, b, c = rec["box"]
        grouped[rec["case"]].append((a, b, c))
        if rec["case"] in (0, 3):
            grouped[rec["case"]].append((a, c, b))
    nodes = sorted(nodes)
    cells = list(pairwise(nodes))
    count = 0
    for cell in product(cells, repeat=3):
        if sum(x[0] for x in cell) >= 2 * GRID:
            continue
        if any(
            cell[i][0] >= cell[(i + 1) % 3][1] + cell[(i + 2) % 3][1] for i in range(3)
        ):
            continue
        for key, region in grouped.items():
            assert any(
                all(p <= ell and r <= q for (ell, r), (p, q) in zip(cell, box))
                for box in region
            ), (key, cell)
        count += 1
    print(
        "PASS",
        len(cells) ** 3,
        "elementary boxes,",
        count,
        "retained in each of the three cases",
    )


def verify(records):
    tables = truth_tables()
    boxes(records)
    for rec in records:
        mix = rec["mix"]
        assert all(len(t) == 3 and all(type(x) is int for x in t) for t in mix)
        assert sum(t[2] for t in mix) == DEN
        for s, mode, m in mix:
            assert m > 0 and s in ALLOWED[rec["case"]]
            assert mode in (1, 2, 3) or 10000 <= mode <= 100000
            if s in (9, 10):
                assert rec["box"][0][0] >= GRID // 2
        assert len(rec["prices"]) == 3
        for tab in rec["prices"]:
            assert len(tab) == 8 and all(len(row) == 8 for row in tab)
            assert all(
                type(x) is int and abs(x) <= 2 * SCALE for row in tab for x in row
            )
            assert tab[7][7] == 0
        t, d, e = rec["prices"]
        for (i, j, k), scores in tables.items():
            lhs = sum(m * scores[s] for s, mode, m in mix)
            assert lhs <= t[i][j] + d[i][k] + e[j][k], (i, j, k)
    print(
        "PASS",
        len(records),
        "triples of price tables,",
        len(records) * 512,
        "integer inequalities",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    verify(read())

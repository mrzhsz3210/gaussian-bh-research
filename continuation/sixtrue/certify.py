"""Integer pointwise comparisons and conversion to lower rectangles."""

from itertools import combinations, product
from itertools import combinations_with_replacement as rep
from math import comb
from pathlib import Path

from seeds import ONE

S = 1 << 18
CLEAR = 798
UNIT = S * CLEAR
POWERS = (1, 2, 4)


def valid(seq, size, cap=128 * S):
    assert len(seq) == size and all(type(x) == int and abs(x) <= cap for x in seq)
    return seq


def labels(n, gates):
    m = 7 - n
    return sorted(
        {tuple(sum(x >= s for x in a) for s in gates) for a in rep(range(8), m)}
    )


def lattice(n, gates, dep):
    g = labels(n, gates) if dep else [()]
    return [(x, y) for y in g for x in rep(range(8), n - 1)]


def verify_lipschitz(row):
    n = row["n"]
    g = row["gates"]
    dep = row["joint"]
    order = lattice(n, g, dep)
    ids = {z: i for i, z in enumerate(order)}
    links = []
    for i, (x, y) in enumerate(order):
        for t in set(x):
            if t == 0:
                continue
            k = list(x)
            k[k.index(t)] -= 1
            j = ids[(tuple(k), y)]
            links.append((i, j, t - 1))
        for k in range(len(y)):
            w = list(y)
            w[k] += 1
            if (x, tuple(w)) in ids:
                links.append((i, ids[(x, tuple(w))], 7 + k))
    assert len(row["f"]) == 7
    charges = []
    for func in row["f"]:
        valid(func, len(order))
        assert min(func) == 0
        bill = [0] * (7 + len(g))
        for i, j, a in links:
            d = func[j] - func[i]
            assert d >= 0, (i, j, a, d)
            bill[a] = max(bill[a], d)
        charges.append(bill)
    return charges, ids, len(links) * 7


def prices(row):
    n = row["n"]
    g = row["gates"]
    assert n == 6 and g == [2, 3]
    assert row["joint"] is True
    assert row["cut"] == 8
    assert len(row["bands"]) == len(g)
    for lo, hi in row["bands"]:
        assert 0 <= lo < hi <= ONE
    assert (
        len(row["transfer"])
        == len(row["aux"])
        == len(row["actions"])
        == len(row["w"])
        == len(g)
    )
    for v in row["transfer"] + row["aux"]:
        valid(v, 33)
    assert all(sum(x) == 0 for x in zip(*row["aux"]))
    for v in row["actions"]:
        assert min(valid(v, len(POWERS))) >= 0
    c = dict(zip(rep(range(8), 3), valid(row["c"], 120)))
    assert c[(7, 7, 7)] == 0
    w = [dict(zip(rep(range(8), 2), valid(v, 36))) for v in row["w"]]
    return c, w


def pointwise(row):
    n = row["n"]
    g = row["gates"]
    m = 7 - n
    C, W = prices(row)
    charges, ids, links = verify_lipschitz(row)
    triples = list(combinations(range(n), 3))
    pairs = list(combinations(range(n), 2))
    ht = comb(n, 3)
    hp = m * comb(n, 2)
    den = 133 * ht * hp
    solved = 0
    for t in rep(range(8), n):
        c = sum(C[tuple(t[i] for i in idx)] for idx in triples)
        w = [sum(wi[(t[i], t[j])] for i, j in pairs) for wi in W]
        rest = [t[:j] + t[j + 1 :] for j in range(n)]
        count = [sum(x < k for x in t) for k in range(8)]
        for a in rep(range(8), m):
            dg = tuple(sum(x >= s for x in a) for s in g)
            r = max(k for k in range(8) if count[k] + sum(x < k for x in a) >= k)
            y = dg if row["joint"] else ()
            rhs = c * (den // ht) + sum(x * z for x, z in zip(dg, w)) * (den // hp)
            for x, context in zip(t, rest):
                k = ids[context, y]
                if x > 0:
                    rhs += row["f"][x - 1][k] * (den // (133 if x == 7 else 1))
                if x < 7:
                    rhs -= row["f"][x][k] * den
            gap = S * count[r] * den - rhs * max(1, r)
            assert gap <= 0, (t, a, gap)
            solved += 1
    return charges, solved, links


def tensor(row, s, charges):
    """Edges 0,1,2 in cyclic order. Each edge has a second correction
    only on the obtuse half; all coefficients include CLEAR."""
    n = row["n"]
    m = 7 - n
    C, W = prices(row)
    gate = s >= 0
    sizes = [7, 1 if gate else 7, 7]
    single = [0, 0]
    edges = []
    for e in range(3):
        a, b = sizes[e], sizes[(e + 1) % 3]
        edges.append([[0, 0], [[0] * (a * b) for j in range(2)]])
    triple = [0] * (49 * sizes[1])

    def add(i, j, k, v, edge=-1):
        if v == 0:
            return
        u = [i, j, k]
        active = [a for a in range(3) if u[a] != sizes[a]]
        if len(active) == 3:
            assert edge < 0
            triple[(i * sizes[1] + j) * 7 + k] += v
        elif len(active) == 2:
            e = next(t for t in active if (t + 1) % 3 in active)
            assert edge in (-1, e)
            b = (e + 1) % 3
            index = u[e] * sizes[b] + u[b]
            edges[e][1][1][index] += v
            if edge < 0:
                edges[e][1][0][index] += v
        elif len(active) == 1:
            a = active[0]
            pair = single if edge < 0 else edges[edge][0]
            if gate and a == 1:
                pair[1] += v
            else:
                pair[0] += (u[a] + 1) * v
        else:
            single[0] += 140 * v

    def val(i, j, k):
        if i >= 8 or j > sizes[1] or k >= 8:
            return 0
        if gate:
            return W[s][tuple(sorted((i, k)))] if not j else 0
        return C[tuple(sorted((i, j, k)))]

    for i, j, k in product(*(range(d + 1) for d in sizes)):
        v = sum(
            (-1) ** (a + b + c) * val(i + a, j + b, k + c)
            for a, b, c in product((0, 1), repeat=3)
        )
        add(i, j, k, v * CLEAR)
    for e in range(2) if gate else range(3):
        a, b = e, (e + 1) % 3
        if gate and a == 1:
            a, b = b, a
        for z in range(7):
            for t in [7 + s] if gate else range(7):
                coeff = charges[z][t] * (
                    n * m * (CLEAR // 2) if gate else n * (n - 1) * (CLEAR // 3)
                )
                if not coeff:
                    continue
                for tag, sign in ((z + 1, 1), (z, -1)):
                    den = 133 if tag == 7 else 1
                    assert coeff % den == 0
                    for value, h in ((tag, 1), (tag - 1, -1)):
                        if value < 0:
                            continue
                        u = list(sizes)
                        u[a] = value
                        u[b] = 0 if gate else t
                        add(*u, sign * h * (coeff // den), edge=e)
    return single, edges, triple


def write_case(row, path, goals):
    charges, solved, links = pointwise(row)
    g = row["gates"]
    assert len(goals) == 1 + len(g)
    with Path(path).open("w", encoding="ascii", newline="\n") as out:

        def emit(*values):
            assert all(type(z) == int and abs(z) < 1 << 32 for z in values)
            print(*values, file=out)

        emit(7002, len(goals))
        for a in range(len(goals)):
            s = a - 1
            if s < 0:
                p = [-(CLEAR // 3) * sum(x) for x in zip(*row["transfer"])]
                lines = [p, p, p]
                k = [0] * 3
                lo, hi = 0, 0
            else:
                x = [(CLEAR // 2) * t for t in row["aux"][s]]
                p = [CLEAR * t for t in row["transfer"][s]]
                lines = [x, x, p]
                k = [CLEAR * t for t in row["actions"][s]]
                lo, hi = row["bands"][s]
            emit(row["n"], row["cut"], a, lo, hi, goals[a] * CLEAR)
            emit(*k)
            for line in lines:
                emit(*line)
            un, edge, triple = tensor(row, s, charges)
            emit(*un)
            for c, q in edge:
                emit(*c)
                for v in q:
                    emit(*v)
            emit(*triple)
    return solved, links

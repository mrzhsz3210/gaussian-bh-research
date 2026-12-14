"""Direct labelled replay of the six-test integer inequalities at 5%.

This implementation reads raw prices, without importing the supplied
enumerators. It uses cumulative rank counts on all 7^6 labelled outcomes.
It does not replace the continuous estimates or the transfer arguments.
"""

import json
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
I = np.int64
N = 7**6
M = np.arange(N, dtype=I)
# Zero-based bins. Success at rank k means the bin is strictly below k.
X = [(M // 7**j) % 7 for j in range(6)]
R = np.zeros(N, dtype=I)
for k in range(1, 7):
    R[np.sum([b < k for b in X], axis=0) >= k] = k
assert np.all(np.sum([b < R for b in X], axis=0) == R)


def get(name):
    def checked_int(s):
        i = int(s)
        if abs(i) >= 10**8:
            raise ArithmeticError("Outside the integer budget")
        return i

    def reject(s):
        raise ValueError(s)

    return json.loads((HERE / name).read_text(encoding="utf-8-sig"),
                      parse_int=checked_int, parse_float=reject, parse_constant=reject)


def score(n):
    # Units of 1/60. The coefficient checks below use < 10^8 per
    # component, at most 100 terms, multipliers <= 720 and a signed
    # 64-bit accumulator. All rank denominators divide 60.
    return (60 // np.maximum(R, 1)) * np.sum([j < R for j in X[:n]], axis=0)


def unpack(values, d):
    """Decode lexicographic prices by indexing the full tensor."""
    if d == 2 and len(values) == 49:
        return np.array(values, dtype=I).reshape(7, 7)
    out = np.empty((7,) * d, dtype=I)
    if d == 3 and len(values) == 196:
        # The third coordinate has a distinguished role.
        for (a, b), row in zip(combinations_with_replacement(range(7), 2),
                               np.reshape(values, (28, 7)), strict=True):
            out[a, b] = out[b, a] = row
    else:
        opts = combinations_with_replacement(range(7), d)
        by_key = dict(zip(opts, values, strict=True))
        for t in product(range(7), repeat=d):
            out[t] = by_key[tuple(sorted(t))]
    return out


def lookup(values, indices):
    matrix = unpack(values, len(indices))
    return matrix[tuple(X[i] for i in indices)]


def four(p, paired):
    assert p["tags"] == [3]
    assert p["scale"] == (36000 if paired else 60000)
    assert p["lo"] == ([0, 4, 2] if paired else 4)
    same = p["name"][0] == p["name"][1]
    cuts = {"A": (0, 2400), "B": (2400, 5000), "C": (5000, 120000)}
    specifications = []
    for tag in (p["name"][:1] if same else p["name"]):
        left, right = cuts[tag]
        specifications.extend([[left, 120000], [left, right]])
    assert specifications == [g["bounds"] for g in p["gates"]]
    rhs = np.zeros(N, dtype=I)
    if paired:
        assert len(p["truth"]) == 2
        for j, entry in enumerate(p["truth"]):
            a, b = 2*j, 2*j + 1
            rhs += 4 * lookup(entry["R"], (a, b))
            for k in {0, 1, 2, 3} - {a, b}:
                rhs += 2 * lookup(entry["C"], (a, b, k))
    else:
        for t in combinations(range(4), 3):
            rhs += 3 * lookup(p["C"], t)
    # Failure patterns of the two signals, counted with their labels.
    active = np.any(np.array(X[:4]) < 6, axis=0)
    at = [np.maximum(0, np.minimum(2, z - 1)) for z in X[4:]]
    for g, row in enumerate(p["gates"]):
        cut = 2 + g % 2
        fails = (X[4+g//2] >= cut).astype(I)
        if same:
            fails += X[5] >= cut
        else:
            fails *= 2
        if paired:
            charge = row["nu"] * active
            for i, j in combinations(range(4), 2):
                kind = 0 if j < 2 else 1 if i >= 2 else 2
                charge = charge + lookup(row["W"][kind], (i, j))
            rhs += 2 * fails * charge
        else:
            charge = 6 * row["nu"] * active
            for e in combinations(range(4), 2):
                charge = charge + lookup(row["W"], e)
            rhs += fails * charge
    if same:
        a, b = np.minimum(*at), np.maximum(*at)
        gates = 3*a - a*(a+1)//2 + b
        width = 6
    else:
        gates = 3*at[0] + at[1]
        width = 9
    # Every other truth has just one mark at bin index 3. Count
    # marked neighbours directly, distinguishing the partner if paired.
    marks = np.array(X[:4]) >= 3
    for i in range(4):
        if paired:
            indices = 3 * marks[i ^ 1] + marks[2 - 2*(i//2):4 - 2*(i//2)].sum(axis=0)
            vector = p["truth"][i//2]["U"]
        else:
            indices = marks.sum(axis=0) - marks[i]
            vector = p["U"]
        potential = np.reshape(np.array(vector, dtype=I), (5, 6 if paired else 4, width))
        # Sentinel for a zero boundary potential.
        ext = np.pad(potential, ((1, 2), (0, 0), (0, 0)))
        diff = ext[X[i], indices, gates] - ext[X[i]+1, indices, gates]
        rhs += (1 if paired else 3) * diff
    need = p["scale"] * (4 if paired else 12) * score(4)
    assert np.all(60*rhs >= need)
    return int(np.count_nonzero(60*rhs == need))


def parts(case, size):
    # M has two designated edges. The other cases only distinguish
    # whether one or two of the first vertices are in the tuple.
    def edge(a, b):
        if case != "M":
            k = 1 if case == "Q" else 2
            return int(a < k) + int(b < k)
        if a//2 == b//2:
            return 2
        return int(max(a, b) == 4)

    for t in combinations(range(5), size):
        if size == 2:
            yield edge(*t), t
            continue
        e = list(combinations(t, 2))
        types = [edge(*pair) for pair in e]
        if case == "M":
            g = 2 if 4 not in t else int(2 in types)
        else:
            g = sum(x < (1 if case == "Q" else 2) for x in t)
        odd = [a for a, b in zip(e, types, strict=True) if types.count(b) == 1]
        if odd:
            assert len(odd) == 1
            t = (*odd[0], sum(t) - sum(odd[0]))
        yield g, t


def five(p):
    J = 2 if p["case"] == "Q" else 3
    score_rows = p["parts"]
    assert len(score_rows) == (1 + len(p["gates"])) * J
    rhs = np.zeros(N, dtype=I)
    for row, entry in enumerate(score_rows):
        group, block = row % J, row // J
        g = [t for r, t in parts(p["case"], 2 if block else 3) if r == group]
        assert g and 12 % len(g) == 0
        part = sum(lookup(entry["coef"], t) for t in g)
        if block:
            k = p["gates"][block-1][0]
            assert k in (-3, -2, 2, 3)
            part *= X[5] >= k if k > 0 else X[5] < -k
        rhs += (12 // len(g)) * part
    slack = 60*rhs - 12*48000*score(5)
    assert np.min(slack) >= 0
    return int(np.count_nonzero(slack == 0))


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    assert N == 117649
    for paired, style in [(False, "wide"), (True, "paired")]:
        counts = []
        for tag in ["AA", "AB", "AC", "BB", "BC", "CC"]:
            p = get(f"dawn/n4/prices/{style}_{tag}.json")
            assert p["name"] == tag
            counts.append(four(p, paired))
        print("PASS", style, len(counts)*N, "labelled checks, tight counts", *counts)
    records = get("dawn/n5/prices.json")
    assert len({r["tag"] for r in records}) == len(records) == 20
    counts = [five(row) for row in records]
    print("PASS grouped", len(counts)*N, "labelled checks, tight counts", *counts)
    print("PASS", 32*N, "checks over 32 tables. Finite six-test comparison only.")


if __name__ == "__main__":
    main()

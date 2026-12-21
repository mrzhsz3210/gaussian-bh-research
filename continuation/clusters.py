"""Seven tests with clustered genuine coordinates. See clusters.md.

Uses the certified pair bounds in two_groups.py and reads integer tables only.
The angular curves use the same quadrature convention as seven_upper.py.
"""

import json
import sys
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, lcm
from pathlib import Path

import numpy as np
from flint import arb, ctx

from seven_upper import Bank, ceil, diffs, real
from two_groups import BIN, PAIR_BOUND, PAIRS, SCALE, show, tables

ALL = json.loads(Path(__file__).with_name("near.json").read_text(encoding="utf8"))
SINGLE = {4: (760, 875), 5: (900, 965), 6: (965, 993)}
# Additional thresholds per split, all in units of 1e-4.
CUTS = {
    (1, 3): (9950, 9930),
    (2, 2): (9981, 9976),
    (1, 4): (9986, 9981),
    (2, 3): (9990, 9985),
    (1, 5): (9983, 9979),
    (2, 4): (9984, 9981),
    (3, 3): (9978, 9975),
}


def symmetric(row, gap):
    mat = [[0] * 8 for _ in range(8)]
    where = [(i, j) for i in range(8) for j in range(i + gap, 8)]
    for x, (i, j) in zip(row, where, strict=True):
        assert isinstance(x, int) and 0 <= x < 500000
        mat[i][j] = mat[j][i] = x
    return mat


def single_test(n, mat):
    # All signal outcomes relax to the oracle for each multiset of true bins.
    count = 0
    for r in combinations_with_replacement(range(8), n):
        pay = sum(mat[i][j] for i, j in combinations(r, 2))
        for k in range(1, 8):
            v = sum(x < k for x in r)
            if v + (7 - n) >= k:
                assert pay * k >= 100000 * comb(n, 2) * min(v, k)
        count += 1
    assert count == comb(7 + n, n)


def upper_curve(bank, mat, den, cut, slope=0):
    # If slope > 0, include slope * (rho - cut) on the ENTIRE angle range.
    coeff = diffs(mat)
    tv = sum(abs(x) for (i, j), x in coeff.items() if j < 8)
    err = bank.error * tv / den
    terms = [(v, bank.rectangle(i, j)) for (i, j), v in coeff.items()]
    hi = bank.m if slope else ceil(real(cut).acos() / arb.pi() * bank.m)
    assert 1 <= hi <= bank.m and slope >= 0
    peak = None
    for i in range(hi + 1):
        val = sum(c * row[i] for c, row in terms)
        if slope:
            # Use the left endpoint of each adjacent interval, incl. at the right node.
            u = max(0, i - 1)
            val += ceil(slope * bank.unit * ((arb(u) / bank.m).cos_pi() - real(cut)))
        peak = val if peak is None else max(peak, val)
    return F(peak, bank.unit * den) + err


def tensor(a, b, d):
    """Minimum of all per-pair majorants (not the FDP for two replicas)."""
    m = 7 - a - b
    result = np.zeros((8,) * (m + 2), dtype=np.int64)
    for labels in product(BIN, repeat=m + 2):
        i, j, *sig = labels

        def exact(s, u, sig=sig):
            last = max(
                v for v in range(s, s + m + 1) if s + sum(c <= v for c in sig) >= v
            )
            return SCALE * s // last if u <= last else 0

        ga = SCALE * a // max(i, a) if i <= a + m else 0
        gb = SCALE * b // max(j, b) if j <= b + m else 0
        ans = [ga + gb + d["oracle"][i - 1][j - 1]]
        if (a, b) != (1, 3):
            ans.append(exact(a, i) + gb + d[a][i - 1][j - 1])
            c = d[a][j - 1][i - 1] if a == b else d[b][i - 1][j - 1]
            ans.append(ga + exact(b, j) + c)
        if m == 2:
            for u, v in [sig, sig[::-1]]:
                e = int(u <= a + 2)
                ell = int(v <= a + 1)
                loss = F(a, a + 2) * (i == a + 2) * (1 - e) + F(1, b + 1) * (j <= b) * e
                if a == 2:
                    loss += F((i <= a) * ell + a * (i == a + 1) * (1 - ell - e), 8)
                val = ga + gb + d["split"][i - 1][j - 1] - loss * SCALE
                assert val.denominator == 1
                ans.append(int(val))
        truths = [i] * a + [j] * b
        r = max(k for k in range(8) if sum(x <= k for x in truths + sig) >= k)
        f = (SCALE // max(1, r)) * sum(x <= r for x in truths)
        assert f <= min(ans) <= 4 * SCALE
        result[tuple(x - 1 for x in labels)] = min(ans)
    return result


def compare(a, b, M, inside):
    # The seven bin labels are the seven base-8 digits, restored individually.
    n = a + b
    g1, g2 = range(a), range(a, n)
    pieces = [list(combinations(group, 2)) for group in (g1, g2) if len(group) > 1]
    den = lcm(a * b, *(len(u) for u in pieces))
    assert den <= 180 and 4 * SCALE < 500000
    # Keys, terms, sums and their products are bounded by 3*180*500000.
    batch = 8**5
    seen = 0
    for start in range(0, 8**7, batch):
        codes = np.arange(start, start + batch, dtype=np.int64)
        labels = [(codes >> (3 * i)) & 7 for i in range(7)]
        rank = np.zeros_like(codes)
        fd = np.zeros_like(codes)
        for k in range(1, 8):
            votes = sum((x < k).astype(np.int64) for x in labels[:n])
            total = votes + sum((x < k).astype(np.int64) for x in labels[n:])
            hit = total >= k
            rank[hit] = k
            fd[hit] = votes[hit] * (SCALE // k)
        rhs = sum(M[labels[i], labels[j], *labels[n:]] for i in g1 for j in g2) * (
            den // (a * b)
        )
        for terms, mat in zip(pieces, inside, strict=True):
            rhs += sum(mat[labels[i], labels[j]] for i, j in terms) * (
                den // len(terms)
            )
        assert np.min(rhs - fd * den) >= 0
        assert np.all(fd[rank == 0] == 0)
        seen += batch
    assert seen == 8**7
    return seen


def check(fine):
    ctx.prec = 160 if fine else 100
    bank = Bank(fine)
    for n, (lo, mean) in SINGLE.items():
        cfg = ALL[str(n)]
        for name, cut, k in [("single", lo, 0), ("average", mean, cfg["slope"])]:
            mat = symmetric(cfg[name], 0)
            single_test(n, mat)
            val = upper_curve(bank, mat, 100000, F(cut, 1000), k)
            show(f"{n} {name} {cut}/1000", val)
            assert val < 7
    count = 0
    for a, b in PAIRS:
        mats = [symmetric(row, 2) for row in ALL[f"{a}{b}"]]
        d = tables(a, b)
        M = tensor(a, b, d)
        count += compare(a, b, M, [np.array(t, dtype=np.int64) for t in mats])
        base = F(PAIR_BOUND[a, b], 10000)
        for r, target in zip(CUTS[a, b], (F(7), F(702015, 100000)), strict=True):
            val = base + sum(upper_curve(bank, t, SCALE, F(r, 10000)) for t in mats)
            show(f"within {r}/10000", val)
            assert val < target
    print("labelled inequalities", count)
    print("PASS seven tests at 5 percent with one or two clusters")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))

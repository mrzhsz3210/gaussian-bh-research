"""Check the upper-level extension using only integers, fractions, NumPy and Arb.
All witness matrices are untrusted inputs. No LP solver is used in verification.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path

import numpy as np
from flint import arb, ctx

ctx.prec = 96
HERE = Path(__file__).resolve().parent
START = {
    (5, 3): "0.545",
    (5, 4): "0.615",
    (6, 3): "0.515",
    (6, 4): "0.600",
    (6, 5): "0.645",
    (7, 4): "0.565",
    (7, 5): "0.640",
    (7, 6): "0.696",
}


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def exact(x):
    return arb(x.numerator) / x.denominator


def L(k, q):
    a = F(k // 2, k)
    return q + max(0, 2 * q - 1) - max(0, (1 + a) * q - 1) - max(0, (2 - a) * q - 1)


def cuts(k, q):
    c = [i * q / k for i in range(k + 1)]
    return sorted(set(c + [1 - x for x in c]))


def blocks(n, kind):
    if kind == "pair":
        return [
            [(0, 1)],
            [(i, j) for i in range(2) for j in range(2, n)],
            list(combinations(range(2, n), 2)),
        ]
    return [list(combinations(range(n), 2))]


def all_arrays(n, d, kind):
    def rows(m):
        return np.array(list(combinations_with_replacement(range(d), m)), dtype=np.int64)

    if kind != "pair":
        return rows(n)
    x, y = rows(2), rows(n - 2)
    return np.column_stack((np.repeat(x, len(y), axis=0), np.tile(y, (len(x), 1))))


def discrete(k, n, q, kind, W, scale):
    z = cuts(k, q)
    d = len(z) - 1
    grp = blocks(n, kind)
    require(len(grp) == len(W) and 0 < scale <= 10**7, "weights")
    for i, w in enumerate(W):
        require(
            w.shape == (d, d) and w.dtype == np.int64 and w.max() <= 10**8 and w.min() >= -(10**8),
            "matrix",
        )
        if kind != "pair" or i != 1:
            require(np.array_equal(w, w.T), "symmetry")
    x = all_arrays(n, d, kind)
    # The two factors below clear all denominators. All products are < 10^16.
    a = lcm(*range(1, k + 1))
    b = lcm(*(len(g) for g in grp))
    R = np.zeros(len(x), dtype=np.int64)
    for g, w in zip(grp, W):
        for i, j in g:
            R += (b // len(g)) * w[x[:, i], x[:, j]]
    threshold = np.array(
        [
            min([j for j in range(1, k + 1) if (z[i] + z[i + 1]) / 2 <= j * q / k] + [k + 1])
            for i in range(d)
        ],
        dtype=np.int64,
    )

    def oracle(jj):
        # Enumerate the number of rejected non-nulls, matching Lyu-Wang Lemma 5.1.
        ranks = np.arange(1, n + 1, dtype=np.int64)
        val = np.zeros(len(jj), dtype=np.int64)
        for m in range(k - n + 1):
            j = np.max(np.where(jj <= m + ranks, ranks, 0), axis=1)
            val = np.maximum(val, (a * j) // np.maximum(1, m + j))
        return val

    y = np.sort(x, axis=1)
    oracle2 = oracle(threshold[y]) + oracle(threshold[d - 1 - y[:, ::-1]])
    slack = 2 * a * R - scale * b * oracle2
    require(slack.min() >= 0, ("pointwise", k, n, q, kind, slack.min(), x[slack.argmin()]))
    return len(x)


@lru_cache(None)
def quad_error(N):
    # t_i=i^3/(2N^3) on the left half. The other half uses the reflected grid.
    # For i>0 the second derivative bound is 4/t_i^2 and the first is 1/t_i.
    first = arb(1) / (2 * N**3)
    err = first
    interp = first
    for i in range(1, N):
        d = i**3 * first
        h = ((i + 1) ** 3 - i**3) * first
        err += h**3 / (6 * d * d)
        interp = interp.max(h * h / (8 * d))
    return 2 * err + interp


@lru_cache(6)
def nodes(N):
    # Always split also at 1/8 for the correlation split.
    den = 8 * N**3
    left = [4 * i**3 for i in range(N + 1)]
    ticks = sorted(set(left + [den - x for x in left] + [den // 8]))
    data = []
    for i, j in zip(ticks, ticks[1:]):
        rho = (arb(i + j) / (2 * den)).cos_pi()
        data.append((-1 / (1 + rho), -1 / (1 - rho), arb(j - i) / (2 * den), i >= den // 8))
    return data


def mean_bound(z, w, scale, sector, N):
    """Supremum over theta/pi in [0,1], [0,1/8], or [1/8,1]."""
    d = len(z) - 1
    # Start at rho=1, where the two uniforms coincide.
    start = sum(int(w[i, i]) * (z[i + 1] - z[i]) for i in range(d))
    diff = defaultdict(int)
    for i in range(d - 1):
        for j in range(d - 1):
            key = min((i, j), (j, i), (d - 2 - i, d - 2 - j), (d - 2 - j, d - 2 - i))
            diff[key] += int(w[i, j] - w[i + 1, j] - w[i, j + 1] + w[i + 1, j + 1])
    t = [arb(2).sqrt() * (2 * exact(xx) - 1).erfinv() for xx in z[1:-1]]

    def sq(a):
        return a * a

    terms = [
        (sq(t[i] + t[j]) / 4, sq(t[i] - t[j]) / 4, coef) for (i, j), coef in diff.items() if coef
    ]
    current = exact(start)
    top = current if sector != "far" else None
    for x, y, step, after in nodes(N):
        if sector == "near" and after:
            break
        if sector == "far" and after and top is None:
            top = current
        current -= step * sum((c * (a * x + b * y).exp() for a, b, c in terms), arb(0))
        if top is not None:
            top = top.max(current)
    err = quad_error(N) * sum(abs(c) for a, b, c in terms) / 2
    return (top + err) / scale


def verify_one(obj):
    k, n = obj["k"], obj["n"]
    l, r = F(obj["left"]), F(obj["right"])
    require(F(1, 2) <= l < r <= F(k, k + k // 2), (l, r))
    z = cuts(k, r)
    scale = obj["scale"]
    require(type(scale) == int and 1 <= scale <= 10**7, "scale")
    modes = {"all": ["all"]} if n < k - 1 else {"far": ["far"], "pair": ["near", "all", "all"]}
    require(obj["w"].keys() == modes.keys(), "cases")
    target = exact(L(k, l))
    max_bound = arb(0)
    rows = 0
    depth = 0
    for kind, sectors in modes.items():
        W = [np.array(w, dtype=np.int64) for w in obj["w"][kind]]
        rows += discrete(k, n, r, kind, W, scale)
        for N in (256, 512, 1024, 2048, 4096, 8192):
            bound = sum(mean_bound(z, w, scale, part, N) for part, w in zip(sectors, W))
            require(bound.is_finite(), "non-finite enclosure")
            if bound < target:
                break
        require(bound < target, ("continuous", k, n, l, r, kind, bound, target))
        max_bound = max_bound.max(bound)
        depth = max(depth, N)
    return rows, depth, max_bound, target


def run(select=None):
    count = total = 0
    for (k, n), s in START.items():
        if select is not None and (k, n) not in select:
            continue
        records = json.loads((HERE / ("hi-%d-%d.json" % (k, n))).read_text(encoding="utf-8"))
        l = F(s)
        for rec in records:
            require((k, n, l) == (rec["k"], rec["n"], F(rec["left"])), "gap or mismatched case")
            rows, N, upper, goal = verify_one(rec)
            count += 1
            total += rows
            l = F(rec["right"])
            print(
                "PASS",
                k,
                n,
                rec["left"],
                rec["right"],
                rows,
                N,
                upper.str(11),
                "<",
                goal.str(11),
                flush=True,
            )
        require(l == F(k, k + k // 2) and L(k, l) == 1, "end")
    print("PASS intervals", count, "ordered-by-group patterns", total, flush=True)


if __name__ == "__main__":
    run()

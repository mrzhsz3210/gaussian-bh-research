"""Second check. Reconstruct both FDP values by sorting true and zero/one
alternative bins, and use equally spaced midpoint sums from independence.
"""

import itertools as it
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from flint import arb, ctx

ctx.prec = 112
root = Path(__file__).resolve().parent


def check(x, y):
    if not x:
        raise ArithmeticError(y)


def aa(v):
    return arb(v.numerator) / v.denominator


def discrete(k, n, q, B, W, mode, S):
    d = len(B) - 1
    labels = [1 + sum(j * q / k < (B[i] + B[i + 1]) / 2 for j in range(1, k + 1)) for i in range(d)]

    @lru_cache(None)
    def pay(t):
        best = F(0)
        for m in range(k - n + 1):
            v = sorted([0] * m + [labels[i] for i in t] + [k + 1] * (k - n - m))
            r = max([0] + [j for j, b in enumerate(v, 1) if b <= j])
            if r:
                best = max(best, F(r - m, r))
        return best

    size = 2 if mode == "pair" else n
    count = 0
    L = math.lcm(1, 2 * max(n - 2, 1), math.comb(n - 2, 2) or 1, math.comb(n, 2))
    Y = [
        [(i, j) for i, j in it.combinations(range(n), 2) if ((i >= size) + (j >= size)) == o]
        for o in range(len(W))
    ]
    pairs = [(i, j, w, L // len(seq)) for seq, w in zip(Y, W) for i, j in seq]
    for a in it.combinations_with_replacement(range(d), size):
        for b in it.combinations_with_replacement(range(d), n - size):
            t = a + b
            p = tuple(sorted(t))
            two = pay(p) + pay(tuple(d - 1 - x for x in p[::-1]))
            wt = sum(c * w[t[i]][t[j]] for i, j, w, c in pairs)
            check(2 * wt * two.denominator >= two.numerator * S * L, (t, two, wt))
            count += 1
    return count


def integrals(B, W, S, domain, N):
    z = [(aa(t) * 2 - 1).erfinv() * arb(2).sqrt() for t in B[1:-1]]
    dx = [v - u for u, v in zip(B, B[1:])]
    start = aa(sum(W[i][j] * x * y for i, x in enumerate(dx) for j, y in enumerate(dx)))
    D = defaultdict(int)
    n = len(z)
    for i in range(n):
        for j in range(n):
            u, v = sorted((i, j))
            key = (u, v) if u + v <= n - 1 else (n - 1 - v, n - 1 - u)
            D[key] += W[i][j] + W[i + 1][j + 1] - W[i + 1][j] - W[i][j + 1]
    sq = lambda x: x * x
    terms = [(sq(z[i] + z[j]) / 4, sq(z[i] - z[j]) / 4, c) for (i, j), c in D.items() if c]
    err = arb(sum(abs(c) for a, b, c in terms)) / (4 * N)
    peak = None
    for sign in [-1, 1]:
        if domain == "near" and sign == -1:
            continue
        val = start
        left = 3 * N // 4 if sign == 1 and domain == "near" else 0
        end = 3 * N // 4 if sign == 1 and domain == "far" else N
        if not left:
            peak = val if peak is None else peak.max(val)
        for i in range(end):
            r = (arb(sign * (2 * i + 1)) / (4 * N)).sin_pi()
            x = -1 / (1 + r)
            y = -1 / (1 - r)
            val += sign * sum(c * (a * x + b * y).exp() for a, b, c in terms) / (4 * N)
            if i + 1 >= left:
                peak = val if peak is None else peak.max(val)
    return (peak + err) / S


def run(k):
    total = 0
    for fn in sorted(root.glob("hi-%d-*.json" % k)):
        data = json.loads(fn.read_text())
        for rec in data:
            lo, hi = F(rec["left"]), F(rec["right"])
            S = rec["scale"]
            n = rec["n"]
            cut = sorted(set([u for i in range(k + 1) for u in (i * hi / k, 1 - i * hi / k)]))
            target = aa(min(1, 3 * lo - 1, lo * (k + k // 2) / k))
            for mode, W in rec["w"].items():
                total += discrete(k, n, hi, cut, W, mode, S)
                parts = ["near", "all", "all"] if mode == "pair" else [mode]
                for N in [8192, 32768, 131072]:
                    bound = sum(integrals(cut, w, S, d, N) for w, d in zip(W, parts))
                    if bound < target:
                        break
                check(bound < target, ("uniform", k, n, hi, mode, bound, target))
                print("OK", k, n, hi, mode, N, bound.str(10), "<", target.str(10), flush=True)
    print("PASS second check", k, total, flush=True)


if __name__ == "__main__":
    for j in map(int, sys.argv[1:]) if len(sys.argv) > 1 else [5, 6, 7]:
        run(j)

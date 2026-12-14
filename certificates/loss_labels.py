"""Exhaust all labelled residual bins and the possible nested old/new lists.

This finite check uses no dynamic programming, no Gaussian quadrature and
no import from wider.py. Its cuts and speeds must be checked separately.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import json

P = [4099, 4917, 6193, 8462, 8848, 10807, 14019, 14326, 17930, 20869, 50000, 100000]
N = [834, 1667, 2500, 3334, 4167, 5000, 100000]
WEIGHT = [0, 1376, 190223, 298953, 375140, 433598, 480893]


def patterns(negative, old_cap):
    # Each true companion or signal is absent, new only, or on both lists.
    # The anchor is absent before and present after the crossing.
    result = []
    for x in product((0, 1, 2), repeat=5):
        r = x.count(2)
        k = 1 + sum(t != 0 for t in x)
        s = x[:3].count(2)
        if s == 0:
            continue
        loss = Q(s, r) - Q(1 + sum(t != 0 for t in x[:3]), k)
        if loss <= 0:
            continue
        assert 3 <= k <= 6
        d = sum(t != 0 and (j >= 3 or negative[j]) for j, t in enumerate(x))
        limits = []
        for flag, t in zip(negative, x[:3]):
            if t == 0:
                limits.append(100000)
            elif flag:
                limits.append((5000*(r if t == 2 else k)+5)//6)
            else:
                limits.append(old_cap[r, k] if t == 2 else 50000)
        fee = loss*k*WEIGHT[k]*60
        assert fee.denominator == 1
        result.append((tuple(limits), k, d, int(fee)))
    return result


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    data = json.loads(Path(__file__).with_name("left-prices.json").read_bytes())
    # k and r index the old-list residual cap for nonnegative companions.
    from flint import arb, ctx
    ctx.prec = 192
    z = {k: (1-arb(k)/60).erfinv()*arb(2).sqrt() for k in range(1, 7)}
    old_cap = {}
    for r, k in combinations(range(1, 7), 2):
        u = (arb(2).sqrt()**(-1)*(z[r]*z[r]-z[k]*z[k]).sqrt()).erfc()*50000
        old_cap[r, k] = int(u.ceil().unique_fmpz())
    for k, t in z.items():
        u = (1 - arb(153)/1000*t*(-t*t/2).exp()/(2*arb.pi()).sqrt()*120/k)*10**6
        assert WEIGHT[k]-1 < u < WEIGHT[k]

    pair = dict(zip(combinations_with_replacement(P, 2), data["0"], strict=True))
    visited = [0]*4
    slacks = [10**12]*4
    for neg in product([False, True], repeat=3):
        n = sum(neg)
        weights = data[str(n)]
        possible = patterns(neg, old_cap)
        for cuts in product(*(N if flag else P for flag in neg)):
            if n:
                price = sum(weights[(0 if n == 3 else len(P))+N.index(u)]
                            if flag else weights[P.index(u)] for u, flag in zip(cuts, neg))
            else:
                price = sum(pair[tuple(sorted(y))] for y in combinations(cuts, 2))
            reward = {}
            for limit, k, d, fee in possible:
                if all(a <= b for a, b in zip(cuts, limit)):
                    reward[k, d] = max(fee, reward.get((k, d), 0))
            # Explicitly test every subset of the potential (rank, count) pairs
            # that has strictly increasing rank and strictly increasing count.
            cells = sorted(reward)
            peak = 0
            for length in range(1, min(4, len(cells))+1):
                for chain in combinations(cells, length):
                    if all(a[0]<b[0] and a[1]<b[1] for a,b in zip(chain, chain[1:])):
                        peak = max(peak, sum(reward[t] for t in chain))
            assert 60*price >= peak, (neg, cuts, 60*price, peak)
            visited[n] += 1
            slacks[n] = min(slacks[n], 60*price-peak)
    assert sum(visited) == 19**3
    print("PASS signed labelled residual bins", *visited, "total", sum(visited))
    print("Minimum price minus loss in units of 1/60000000", *slacks)


if __name__ == "__main__":
    main()

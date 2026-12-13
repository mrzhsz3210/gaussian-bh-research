"""Prove f_{3,4}(q) <= 3q-1 for 4/7 <= q <= 2/3. No floating-point LP required."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, combinations
from flint import arb, ctx

ctx.prec = 90
W = [
    [600, 752, 1122, 896, 1199, 901, 1204, 978, 1348, 1500],
    [752, 904, 674, 448, 451, 451, 754, 528, 898, 1348],
    [1122, 674, 1044, 818, 225, 225, 750, 78, 528, 978],
    [896, 448, 818, 1050, 900, 900, 900, 750, 754, 1204],
    [1199, 451, 225, 900, 900, 900, 900, 225, 451, 901],
]
W += [row[::-1] for row in W[::-1]]
D = {}
for i in range(9):
    for j in range(9):
        # Merge symmetric and reflected terms of the Gaussian density.
        key = min((i, j), (j, i), (8-i, 8-j), (8-j, 8-i))
        D[key] = D.get(key, 0) + W[i][j] - W[i+1][j] - W[i][j+1] + W[i+1][j+1]


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def ball(x):
    return arb(x.numerator) / x.denominator


def grid(q):
    s = [F(0), q/4, q/2, 1-q, 3*q/4]
    return s + [F(1, 2)] + [1-x for x in s[::-1]]


def oracle(p, q):
    # Maximize over a fourth p-value 0 or 1 by applying BH directly.
    f = F(0)
    for a in (0, 1):
        r = max([0] + [i for i, v in enumerate(sorted([*p, a]), 1) if v <= i*q/4])
        if r:
            f = max(f, F(sum(x <= r*q/4 for x in p), r))
    return f


def pointwise():
    require(all(W[i][j] == W[j][i] for i in range(10) for j in range(10)), "symmetry")
    q = F(3, 5)  # The bin ordering is constant throughout the open interval.
    edges = grid(q)
    for bins in combinations_with_replacement(range(10), 3):
        p = [(edges[i] + edges[i+1])/2 for i in bins]
        lhs = (oracle(p, q) + oracle([1-x for x in p], q))/2
        rhs = F(sum(W[i][j] for i, j in combinations(bins, 2)), 3600)
        require(lhs <= rhs, bins)


def bound(q, n):
    edges = grid(q)
    lengths = [b-a for a, b in zip(edges, edges[1:])]
    start = ball(sum(W[i][j]*a*b for i, a in enumerate(lengths)
                     for j, b in enumerate(lengths)) / 1200)
    z = [(2*ball(x)-1).erfinv() * arb(2).sqrt() for x in edges[1:-1]]
    def sq(x):
        return x*x
    coeff = [(sq(z[i]+z[j])/4, sq(z[i]-z[j])/4, c)
             for (i, j), c in D.items() if c]
    # For each sign integrate in t on [0,1], rho=sign*sin(pi*t/2).
    peak = start
    for sign in (-1, 1):
        total = start
        for k in range(n):
            rho = (arb(sign*(2*k+1))/(4*n)).sin_pi()
            left, right = -1/(1+rho), -1/(1-rho)
            total += sign * sum(c*(a*left+b*right).exp()
                                for a, b, c in coeff) / (4800*n)
            peak = peak.max(total)
    # Uniform error for the partial integrals, including points between nodes.
    return peak + ball(F(sum(abs(c) for c in D.values()), 4800*n))


if __name__ == "__main__":
    pointwise()
    print("220 unordered triples certified")
    lo = F(4, 7)
    step = F(1, 10000)
    while lo < F(2, 3):
        hi = min(lo + step, F(2, 3))
        n = max(4096, int(F(6, 1)/step))
        limit = 3*lo-1
        result = bound(hi, n)
        require(result < ball(limit), (lo, hi, n, result, limit))
        print(lo, hi, n, result.str(13), "<", limit, flush=True)
        lo = hi
        step = F(int(step * 11800000), 10000000)
    print("PASS")



"""Finite checks for three true nulls in the one-sided K=5 Gaussian model."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from flint import arb, ctx

ctx.prec = 100
S, N = 10**7, 1024
T = {(3, 4): F(1, 6), (4, 4): F(1, 2), (4, 5): F(1, 10), (5, 5): F(2, 5)}


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def oracle(b):
    return max([F(0)] + [F(i, i+m) for i, x in enumerate(sorted(b), 1)
                         for m in range(3) if x <= i+m])


def copies(b):
    return F(sum(any(sum(w for w, t in zip(p, b) if t <= j) >= j for j in b)
                 for x in ((3, 1, 1), (2, 2, 1)) for p in permutations(x)), 12)


def pointwise():
    failures = {}
    for b in combinations_with_replacement(range(1, 7), 3):
        u, v, w = b
        extra = sum(T.get(edge, 0) for edge in ((u, v), (u, w), (v, w)))
        require(oracle(b) <= sum(oracle([x]) for x in b) + extra, b)
        if oracle(b) > copies(b):
            failures[b] = oracle(b)-copies(b)
    require(failures == {(3, 5, 6): F(1, 6), (3, 6, 6): F(1, 6)}, failures)
    print("PASS all 56 sorted triples, replication deficits", failures)


def moves(x):
    return (int(x[0] > 1 and x[1] == 1), int(x[0] == 3 and x[1] <= 2),
            int(x[1] == 3 and x[2] <= 2))


def switch():
    # Categories: 1 means <=2h, 2 means (2h,3h], 3 means >3h.
    for x, y in product(product(range(1, 4), repeat=3), repeat=2):
        loss = 0
        for b, (v, w) in enumerate(zip(x, y), 1):
            p = [b] + [x+1 if x<3 else 6 for x in (v,w)]
            r = max([0] + [k for k, a in enumerate(sorted(p), 1) if a <= k])
            loss += F(6, b) - (F(6, r) if b <= r else 0)
        a, b, c = moves(x)
        d, e, f = moves(y)
        require(loss >= max(0, 1-a-c, 1-d-f, 1-c-f,
                            2-b-e-2*(c+f), 5-3*(a+d)-4*(b+e)-2*(c+f)), (x, y))
    print("PASS 729 pairs of switching paths")


def up(v):
    return int((S*v).upper().ceil().unique_fmpz())


def angular():
    h = arb(11)/500
    z = [arb(0)]+[(2*j*h-1).erfinv()*arb(2).sqrt() for j in (1, 2, 3)]
    require((2*5*h-1).erfinv()*arb(2).sqrt() < -1, "density")
    g = [arb(0)]+[(-x*x/2).exp() / ((2*arb.pi()).sqrt()*h) for x in z[1:]]
    w = [2*g[j]-g[j-1]-g[j+1] for j in (1, 2)]
    table = [(0, 0)]
    for i in range(1, N):
        c = (arb(i)/(8*(N-i))).sqrt()
        table.append(tuple(up((v*c).erf()) for v in w))
    table.append((S, S))
    p = 802*S//1000
    slope = 585*S//1000
    intercept = 592*S//1000
    low = 10*S*N
    for i in range(1, N+1):
        a, b = table[i]
        for j in range(1, i+1):
            c, d = table[j]
            loss = max(0, p-a-b, p-c-d, p-b-d, 2*p-a-c-2*(b+d),
                       5*p-7*(a+c)-2*(b+d))
            low = min(low, N*loss+6*slope*(i+j-2))
    require(low >= 6*N*intercept, low)
    end = F(11, 2) + F(43, 10)*F(11, 500) - F(3*intercept-2*slope, S)
    require(end == F(24943, 5000), end)
    print("PASS", N*(N+1)//2, "closed cells, intercept >=", F(low, 6*N*S))
    print("PASS q <= 11/100, pairwise nonpositive truth, FDR/h <=", end)


if __name__ == "__main__":
    pointwise()
    switch()
    angular()

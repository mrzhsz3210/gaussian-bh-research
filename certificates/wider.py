"""Check the four-true-null extension to [0.049879, 0.050134].

This calculation uses the central upper certificate, the global-null
Hermite bounds, and the dilation and radial arguments. See wider.md for
the dependencies. No LP solver is used by the checker.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as multi, product
import json
from pathlib import Path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
A = F(153, 1000)
Q = F(1, 20)
U = F(1001, 20000)
B = F(5014534687, 10**11)
L, H = F(49879, 10**6), F(50134, 10**6)
UNIT = 10**5
S = 10**6


def real(t):
    return arb(t.numerator) / t.denominator


def cuts():
    def z(t, k):
        return (1 - k*real(t)/3).erfinv()*arb(2).sqrt()

    def up(x, factor):
        val = int((x * factor).ceil().unique_fmpz())
        assert val-1 < x*factor < val
        return val

    def slack(q, k):
        x = z(q, k)
        return 1 - 6*real(A)*x*(-x*x/2).exp() / (k*real(q)*(2*arb.pi()).sqrt())

    speed = {}
    for k in range(1, 7):
        assert 0 < slack(L, k) < slack(Q, k)
        speed[k] = F(up(slack(Q, k), S), S)

    def minus(k):
        return (5000*k+5)//6

    losses = []
    for k, g, s, a in product(range(3, 7), (1, 2), range(1, 4), range(3)):
        if a > g or not s+1+g <= k <= 4+g:
            continue
        r = s+a
        loss = g-F(k*a, r)
        if loss <= 0:
            continue
        diff = z(Q, r)**2 - z(Q, k)**2
        assert diff > 0
        pos = up((diff/2).sqrt().erfc()/2, UNIT)
        losses.append((k, g, s, pos, minus(r), loss*speed[k]))

    pos = sorted({b[3] for b in losses} | {UNIT//2, UNIT})
    neg = sorted({b[4] for b in losses} | {minus(k) for k in range(3, 7)} | {UNIT})
    assert pos == [4099, 4917, 6193, 8462, 8848, 10807, 14019, 14326, 17930, 20869, 50000, 100000]
    assert neg == [834, 1667, 2500, 3334, 4167, 5000, 100000]
    print("Upper weights in millionths", *(int(t*S) for t in speed.values()))
    print("Residual cuts in hundred thousandths", pos, neg)
    return pos, neg, losses


def worst(positive, negative, losses):
    # Activations with a drop in FDP must be strictly ordered in both
    # the new rank k and the auxiliary count d. Every kth update reads
    # only prior ranks. Dropping other constraints enlarges the maximum.
    old = {0: F(0)}
    N = len(negative)
    for k in range(3, 7):
        new = old.copy()
        for rank, g, s, a, b, cost in losses:
            if rank != k:
                continue
            for j in range(N+1):
                d = g+j
                i = k-1-d
                if i < 0 or i > sum(v <= UNIT//2 for v in positive):
                    continue
                if j > sum(v <= (5000*k+5)//6 for v in negative):
                    continue
                if (min(i, sum(v <= a for v in positive))
                        + min(j, sum(v <= b for v in negative)) < s):
                    continue
                cand = cost+max(val for t, val in old.items() if t < d)
                new[d] = max(new.get(d, F(0)), cand)
        old = new
    return max(old.values())


def pair_cost(pos, table, panels):
    # Price function of two uniform residual ranks. Both marginals
    # have the same cuts. One midpoint per angular interval.
    def w(i, j):
        return table[min(i, j), max(i, j)]

    start = sum((b-a)*w(b, b) for a, b in zip([0]+pos, pos))
    grid = dict(zip(pos, pos[1:]))
    z = {v: (1-arb(2*v)/UNIT).erfinv()*arb(2).sqrt() for v in grid}
    terms = []
    for a, b in multi(grid, 2):
        cost = w(a, b) - w(a, grid[b]) - w(grid[a], b) + w(grid[a], grid[b])
        if cost:
            # Identical cuts have exactly zero difference. Generic ball
            # exponentiation on an interval straddling zero is undefined.
            x = (z[a]+z[b])**2/4
            y = arb(0) if a == b else (z[a]-z[b])**2/4
            assert x.is_finite() and y.is_finite() and x >= 0 and y >= 0
            terms.append((x, y, cost*(1 if a == b else 2)))
    run = arb(start)/UNIT
    top = run
    for k in range(panels):
        u = (arb(2*k+1)/(2*panels)).cos_pi()
        step = sum(d*(-x/(1+u)-y/(1-u)).exp() for x, y, d in terms)
        run -= step/(2*panels)
        top = top.max(run)
    # Each angular density is unimodal, bounded by 1/2, with total
    # variation <= 1. Charge the midpoint and nearest-node errors.
    err = 3*sum(abs(d) for x, y, d in terms)
    return (top+arb(err)/(4*panels))/S


def mean(grid, values):
    assert len(grid) == len(values)
    return sum((b-a)*values[b] for a, b in zip([0]+grid, grid))


def residual(panels):
    ctx.prec = 128
    pos, neg, losses = cuts()
    rows = json.loads((HERE/"left-prices.json").read_bytes())
    for n in range(4):
        row = rows[str(n)]
        assert all(type(x) is int and 0 <= x < 4*S for x in row)
        if n == 0:
            W = dict(zip(multi(pos, 2), row, strict=True))
        else:
            m = len(pos) if n < 3 else 0
            a = dict(zip(pos if m else [], row[:m], strict=True))
            b = dict(zip(neg, row[m:], strict=True))
        seen = 0
        for I, J in product(multi(pos, 3-n), multi(neg, n)):
            value = worst(I, J, losses)
            if n == 0:
                price = sum(W[e] for e in combinations(I, 2))
            else:
                price = sum(a[v] for v in I) + sum(b[v] for v in J)
            assert price >= value*S
            seen += 1
        assert seen == [364, 546, 336, 84][n]
        if n == 0:
            slope = 2*pair_cost(pos, W, panels)
        else:
            v = n*mean(neg, b) + ((3-n)*mean(pos, a) if n < 3 else 0)
            slope = real(F(2*v, 3*UNIT*S))
        print("Negative peers", n, "states", seen, "bound", slope.str(12), flush=True)
        assert slope.is_finite() and 0 < slope < real(F(191, 1000))


def window(refined):
    sys.path.insert(0, str(HERE/"dawn/n5"))
    import dilation
    import radial

    ctx.prec = 160 if refined else 112
    # Left side. Use the upper level Q instead of 0.0502 for the
    # one-sided radial integral. Test the costs before rounding up.
    c = F(89, 20)
    pen = dilation.score(4, c, Q, 4096 if refined else 2048)[0]
    assert 0 < A*c < 1 and pen < real(F(177, 100))
    print("Dilation penalty", pen.str(13))
    rate = F(100667, 100000) + F(191, 1000) + A*(F(177, 100) - c*U/Q)
    left = B-U-(Q-L)*rate
    assert rate > 0 and left > F(12, 10**8)

    # Right side. Reuse the full 0.0003 radial labels, and redo the
    # outward integration with extra subdivisions on the bin axis.
    W = json.loads((HERE/"dawn/n5/radial_prices.json").read_bytes())["(4, 1, 710)"]
    radial.audit(radial.labels(4, 1), 4, 1, 710, W)
    steps = 4608 if refined else 3072
    price = sum(radial.expected(W, 4, 1, i, steps) for i in range(1, 7))*4/6
    C = F(100626, 100000)
    assert 0 < price < real(C)
    print("Radial quadrature", steps, "cost", price.str(14))
    c = F(71, 100)
    rate = c*U/Q - F(10065, 10000) + C*(1+c*(H-Q)/(2*Q))
    right = B-U-(H-Q)*rate
    assert 0 < c < 1 and rate > 0 and right > F(15, 10**9)
    assert F(49794, 10**6) <= L < Q < H <= F(50284, 10**6)
    print("Left and right strict margins", left, right)
    print("PASS four-true-null propagation", L, H, "conditional on the central and all-null certificates")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use --fine or no options")
    refined = bool(sys.argv[1:])
    residual(65536 if refined else 32768)
    window(refined)


if __name__ == "__main__":
    main()

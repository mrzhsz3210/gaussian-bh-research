"""Seven tests. A finite counterexample for the monotone, one-sided Gaussian model.
Pure python-flint and exact fractions, no simulation. All rounded bounds are outward.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from flint import arb, ctx

ctx.prec = 112
Q = F(1, 10**7)
H = Q / 7
T = F(1, 2)
R = F(9, 20)
S = F(1, 6)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def ball(a):
    return arb(a.numerator) / a.denominator


def quant(a):
    return arb(2).sqrt() * (2 * a - 1).erfinv()


def bh(ps):
    r = max([0] + [j for j, p in enumerate(sorted(ps), 1) if p <= j * H])
    return F(sum(p <= r * H for p in ps[:5]), max(r, 1))


def score(u, v, w):
    a = 1 if u <= 2 * H else 4 * H if u <= T else 2 * H
    b = 1 if v <= 2 * H else 4 * H
    return bh([u, u, v, v, w, a, b])


def two_way(u, v):
    a = score(u, v, 1)
    b = score(u, 1, 1)
    c = score(1, v, 1)
    return a - b - c


def model_check():
    require(R * R + S * S < 1 and 7 * H < T, "model")
    # These are right endpoints of all decision bins, including jumps at 2h and 1/2.
    grid = [j * H for j in range(1, 8)] + [T, F(1)]
    D = defaultdict(F)
    for i, u in enumerate(grid[:-1]):
        for j, v in enumerate(grid[:-1]):
            u1, v1 = grid[i + 1], grid[j + 1]
            D[max(u, v), min(u, v)] += (
                two_way(u, v) - two_way(u1, v) - two_way(u, v1) + two_way(u1, v1)
            )
    D = {k: v for k, v in D.items() if v}
    exact = {
        (2 * H, 2 * H): F(1, 15),
        (5 * H, 2 * H): F(-2, 5),
        (6 * H, 2 * H): F(-1, 3),
        (6 * H, 4 * H): F(-1),
        (6 * H, 6 * H): F(2, 3),
        (T, 2 * H): F(1, 3),
    }
    require(D == exact, ("pair coefficients", D))
    for u, v, w in product(grid, repeat=3):
        G = score(u, v, 1)
        J = F(w <= H) if u <= T else F(w <= 2 * H, 2)
        require(
            score(u, v, w) >= G + J - 2 * (int(u <= Q and w <= Q) + int(v <= Q and w <= Q)),
            (u, v, w),
        )
    widths = [v - u for u, v in zip([0] + grid, grid)]
    singles = sum(d * (score(u, 1, 1) + score(1, u, 1)) for d, u in zip(widths, grid))
    require(singles == 6 * H - F(2, 3) * H, ("marginals", singles))
    print(
        "PASS direct BH on", len(grid) ** 3, "cells; two-variable coefficients and marginals exact."
    )
    return D


def conditional(a, b, r, n):
    # B_r(a,b)/q. The integrand is decreasing in x in [0,1].
    if a > b:
        a, b = b, a
    z = quant(ball(b))
    rho = ball(r)
    sd = (2 * (1 - rho * rho)).sqrt()
    # Grid endpoints x_j = j^2 / n^2. Enclose by the two endpoint sums.
    before = arb(1)
    low = arb(0)
    high = arb(0)
    step = ball(a) / (n * n)
    for j in range(1, n + 1):
        after = (1 + ((z - rho * quant(step * (j * j))) / sd).erf()) / 2
        high += (2 * j - 1) * before
        low += (2 * j - 1) * after
        before = after
    return low.union(high) * ball(a / Q) / (n * n)


def run(n=8192, integrate=conditional):
    D = model_check()
    values = {ij: integrate(*ij, R, n) for ij in D}
    vv = integrate(H, T, S, n) - integrate(2 * H, T, S, n) / 2
    leak = (ball(2 * H / Q) - values[T, 2 * H]) / 3
    change = sum(ball(c) * values[ij] for ij, c in D.items() if ij != (T, 2 * H))
    tails = 2 * (integrate(Q, Q, S, n) + ball(Q))
    result = 1 + vv - leak + change - tails
    # A weaker decomposition has a useful scale monotonicity.
    # Drop B(2h,2h)/15 and replace B(6h,6h) by B(6h,4h).
    coarse = 2 * values[5 * H, 2 * H] / 5 + (values[6 * H, 2 * H] + values[6 * H, 4 * H]) / 3
    losses = leak + coarse + tails + ball(21 * Q)
    globalcap = ball(1 + 21 * Q)
    print("W gain / q:", vv.str(13))
    print("V cost / q:", leak.str(13))
    print("UV correction / q:", change.str(13))
    print("WU and WV error allowance / q:", tails.str(13))
    print("Enclosure of the lower-bound expression:", result.str(16))
    print("All-null upper bound / q:", globalcap.str(14))
    require(result > ball(F("1.00016")) > globalcap, "strict separation")
    print("PASS: q=1/10^7, mixed FDR/q > 1.00016 > 1.0000021 >= s7(q)/q.")
    require(quant(ball(Q)) < -5, "small-tail domain")
    require(vv > ball(F(725, 10**6)) and losses < ball(F(697, 10**6)), ("endpoint", vv, losses))
    print("Endpoint gain > 0.000725. Combined cost < 0.000697:", losses.str(13))
    print("PASS endpoint for the continuous range proof, 0 < q <= 1/10^7.")
    return result


if __name__ == "__main__":
    run()

"""Local checks for the explicit small-level comparison in six tests.

These use the rational coefficients from v1.4.0 one4.py and paired4.py.
They do not replace the separate radial certificates of that release.
"""

import argparse
from fractions import Fraction as F
from itertools import pairwise, product

from flint import arb, ctx


def fdp(real, alternative):
    # Direct counts at every rank, without sorting the combined observations.
    last = F(0)
    for k in range(1, len(real) + len(alternative) + 1):
        n = sum(x <= k for x in real)
        if n + sum(x <= k for x in alternative) >= k:
            last = F(n, k)
    return last


def paths(x, start=2, end=5):
    # Start bounds the least rank for the assigned alternative from below,
    # end bounds the least rank for the distant one from above.
    states = list(product(range(start, 6), range(2, end + 1)))
    opt = dict.fromkeys(states, F(0))
    weights = (F(1), x)
    grid = sorted({w * k for w in weights for k in range(5)})
    for left, right in pairwise(grid):
        point = (left + right) / 2
        truth = [1 + sum(w * k < point for k in range(1, 5)) for w in weights]
        opt = {
            (a, b): (right - left) * fdp(truth, [a, b])
            + max(y for (u, v), y in opt.items() if u >= a and v <= b)
            for a, b in states
        }
    return max(opt.values())


def chords():
    base = sorted({F(a, b) for b in range(1, 5) for a in range(b + 1)})
    expected = [-F(3, 8), -F(1, 2), -F(2, 3), -F(1, 2), -F(3, 8)]
    gaps = []
    for x in base:
        cost = paths(x)
        gaps.append(cost - 3 * (1 + x) / 2)
        assert gaps[-1] <= -(1 - x) / 2 + F(2, 3) * max(0, 1 - 4 * x)
        assert cost <= F(5, 3) * (1 + x)
        assert paths(x, 4, 4) <= F(3, 2) * (1 + x) - (1 - x) / 2
        assert paths(x, 4, 3) <= F(5, 4) * (1 + x)
    assert gaps == [F(1, 6), *expected, F(0)]
    print("radial vertices", len(base), "gaps", *gaps)


def count_both():
    def g(a):
        return F((a <= 2) + (a <= 4), 2)

    coarse = refined = cross = exceptional = 0
    for x, y, a, b in product(range(1, 7), range(1, 8), range(1, 8), range(1, 5)):
        if abs(x - y) > 1 or (x > 3 and a > 4):
            continue
        cost = (g(x) + g(y)) / 2 - fdp([x, y, 7, 7], [a, b])
        d = int((x <= 2) != (y <= 2)) + int((x <= 2) != (a > 4))
        if not d:
            assert cost >= F(x <= 2 and b <= 3, 3)
            coarse += 1
        if 2 < x <= 4 and 2 < y <= 4 and a > 4 and b <= 3:
            exceptional += 1
        else:
            assert cost >= F(d, 24)
            refined += 1

    def compatible(x):
        for y in range(1, 7):
            if all((x <= k) == (y <= k) for k in (2, 4, 5, 6)):
                for a in range(1, 8):
                    if (x <= 2) == (a > 4):
                        yield y, a

    for x, u in product(range(1, 7), repeat=2):
        special = fdp([x, x, u, u], [7 if v <= 2 else 4 for v in (x, u)])
        for (y, a), (v, b) in product(compatible(x), compatible(u)):
            assert fdp([x, y, u, v], [a, b]) <= special
            cross += 1
    assert (coarse, refined) == (224, 350)
    print(
        "one-group states",
        coarse,
        refined,
        "exceptions",
        exceptional,
        "joint states",
        cross,
    )


def ball(a):
    a = F(a)
    return arb(a.numerator) / a.denominator


def price(text):
    knots = "1/6 1/5 1/4 1/3 2/5 1/2 3/5 2/3 3/4 4/5 5/6 1"
    values = zip(map(F, knots.split()), map(F, text.split()), strict=True)
    return {x: y for x, y in values if y}


PAIR = price("-205/214 0 -40/963 -629/1284 -105/214 -413/642 -1745/1284 0 0 0 0 4/3")
CROSS = price("-9/214 0 0 0 -55/428 0 -315/428 0 0 0 0 1/2")
TRIPLE = price(
    "-143/645 0 0 -173/2064 -1081/2064 -1741/3096 0 -361/1290 -178/1935 0 0 53/90"
)
OUTSIDE = price("-881/5160 0 -11/172 0 -1 -2/9 0 0 -106/387 0 -37/129 346/387")
REMOTE = price("0 0 0 0 -797/1000 -181/1000 -393/1000 0 0 -408/1000 0 1559/1000")


def phi_cdf(x):
    return (-x / arb(2).sqrt()).erfc() / 2


def g(c, distance):
    if not distance:
        return ball(sum(u * v for u, v in c.items()))
    r = ball(distance)
    z = -r / 2
    total = arb(0)
    for u, a in c.items():
        t = ball(u)
        y = t.log() / r
        total += 2 * ball(a) * (phi_cdf(z + y) + t * phi_cdf(z - y) - t * phi_cdf(z))
    return total


def ratio_upper(c):
    """Mills bound on g_c(2R)/Q(R), without evaluating Q(R)."""
    R = arb(10**80)
    total = arb(0)
    for u, a in c.items():
        if u == 1:
            total += 2 * ball(a)
            continue
        assert a < 0
        t = ball(u)
        v = -t.log() / (2 * R)
        # Q(R+t)/Q(R) >= R*(R+t)/(1+(R+t)^2) exp(-R*t-t^2/2)
        factor = t.sqrt() * (-(v**2) / 2).exp()
        part = sum(R * b / (1 + b**2) for b in [R + v, R - v])
        total += 2 * ball(a) * (factor * part - t)
    return total


def prices():
    # The interval maxima are at endpoints by the sign of the derivative.
    for c in (PAIR, CROSS, TRIPLE, OUTSIDE, REMOTE):
        assert all(x == 1 or w < 0 for x, w in c.items())
    assert g(PAIR, 0) < ball("-0.333333")
    for x in ("0.35", "1.65"):
        assert g(PAIR, x) < ball("-0.67")
    for x in ("1.65", "2.5"):
        assert g(PAIR, x) < ball("-0.38")
    for x in ("0.00001", "0.7"):
        assert g(TRIPLE, x) < ball("-0.222227")
    assert g(CROSS, F("0.35")) < ball("-0.12")
    assert g(OUTSIDE, 0) < ball("-0.1")
    assert g(REMOTE, 3) < ball("-0.004")
    tails = [ratio_upper(c) for c in (CROSS, OUTSIDE, REMOTE)]
    assert all(v < ball("-0.14") for v in tails)
    print("three upper ratios below", *(v.str(12) for v in tails))
    assert 20 * 100 * 10**160 * 4**15 < 10**190


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fine", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    ctx.prec = 240 if args.fine else 120
    print("ball arithmetic bits", ctx.prec)
    chords()
    count_both()
    prices()
    print("PASS finite path, state and endpoint checks")


if __name__ == "__main__":
    main()

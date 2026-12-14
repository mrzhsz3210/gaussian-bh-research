"""Exact arithmetic for seven_monotone.md. Run with python -B.

Checks the effect of clipping and the constants used in the extension.
The two endpoint estimates are inputs from review/extension/verify_seven.py.
No numerical integration or probabilistic proof is performed here.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def cells():
    # Units h=2. Only the order 7h < T < 1-7h matters.
    h, q, gate, one = 2, 14, 20, 40
    left = list(range(h, q + 1, h))
    edges = [0, *left, gate, *(one - t for t in reversed(left)), one]
    uv = [(l+r)//2 for l, r in zip(edges, edges[1:])]
    ws = list(range(1, q, h)) + [gate]
    n = 0
    for u, v, w in product(uv, uv, ws):
        true = [u, u, v, v, w]

        def fdp(a, b):
            ps = sorted(true + [a, b])
            r = max([0] + [j for j, x in enumerate(ps, 1) if x <= j*h])
            return F(sum(x <= r*h for x in true), max(r, 1))

        a = one if u <= 2*h else (4*h if u <= gate else 2*h)
        b = one if v <= 2*h else 4*h
        raw = fdp(a, b)
        cut = fdp(min(a, one-u), min(b, one-v))
        exceptional = ((u >= one-q and min(v, w) <= q) or
                       (v >= one-q and min(u, w) <= q))
        check(exceptional or raw == cut, ("clipping", u, v, w))
        n += 1
    check(n == 2048, "cell count")
    print("PASS clipping on 2048 open cells (boundaries have zero probability)")


def exp_lo(x):
    return sum(F(x)**k / factorial(k) for k in range(32))


def tail_hi(x):
    # Mills' upper bound and sqrt(2*pi) > 5/2.
    return 1 / (F(5, 2)*x*exp_lo(x*x/2))


def constants():
    q0, y0, target = F('1e-7'), F('.029'), F('.00002')
    a, b = F(9, 20), F(1, 6)
    check(a*a + b*b < 1, "fixed rank-three feasibility")
    # Sum through 5!, then majorize the tail from 6! by a geometric series.
    e_hi = F('2.72')
    check(sum(F(1, factorial(k)) for k in range(6)) + F(7, 6*720) < e_hi, "e")
    check(F(5, 26)*F(3, 8)/e_hi**13 > q0, "x_q > 5")
    check(7*F(10, 101)*F(3, 8)/e_hi**50 > q0*y0**10, "Mills cutoff")
    check(7/exp_lo(50) < q0, "cutoff below q0")
    d, c = F('.000725'), F('.000697')  # inputs, not re-certified here
    check(d-c-4*q0 == F('.0000276'), "fixed positivity")
    for y in (y0, F(1)):
        value = d*y-c*y*y-4*q0
        check(value > target, "concave lower bound")
        print(f"PASS y={y}, fixed lower bound in units 1e-6: {value*10**6}")

    # Moving case. At z>=10, 1-2/z^2 >= .98 and 1-1/z^2 >= .99.
    check(exp_lo(F('.7')) > 2 and exp_lo(F('1.98')) > 7, "quantile shifts")
    check(F(2, 5)**2 / 84 > F('.043')**2 and F(1, 120) < F('.092')**2,
          "bounds for kappa/z")
    check(F('2.8')*F('.092') < F('.26') and
          (1-F('.26')**2/2)/F('2.51') > F('.38'), "normal density")
    check(F(2, 3)+F(2, 81) > F('.69') and
          F(7, 4)*F('.69')-F(17, 256) > F('1.14'), "log integral")
    gain = F('.38')*F('.043')*F('1.14')/(14*F('1.04'))
    cost = (F(2, 21)*tail_hi(F(27, 8)) + 4*tail_hi(F(4))
            + 8*tail_hi(F(5)) + 147/exp_lo(50))
    check(gain > F('.00127') and cost < F('.00018'), "moving estimates")
    check(gain-cost > F('.001') and F('.001')-4*q0 > target, "moving bound")
    check((F('.38')*F('1.14')/14)**2 > 120*F('.00282')**2 and
          F('.00282')-cost > F('.0026'), "limiting margin")
    print("PASS rational comparisons, conditional on the cited bivariate endpoint bounds")


if __name__ == "__main__":
    cells()
    constants()

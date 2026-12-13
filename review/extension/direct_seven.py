"""Direct evaluation of the complete seven-dimensional example.
Two independent normals X and Z give a rank-two model. The trivariate CDF
reduces to bivariate CDFs on a plane. No error estimates for isolated blocks
or coefficients from verify_seven.py are used.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from flint import acb, arb, ctx

ctx.prec = 192


def need(ok, descr):
    if not ok:
        raise ArithmeticError(descr)


def num(f):
    return arb(f.numerator) / f.denominator


def quantile(p):
    return -(2 * p).erfcinv() * arb(2).sqrt()


def cdf(z):
    return (-z / arb(2).sqrt()).erfc() / 2


def bivar(px, py, x, y, c):
    # Plackett derivative integrated with Arb complex ball quadrature.
    # In the open unit disk, the square root below is the principal branch.
    # Refuse every disk touching the unit circle for an analyticity check.
    if c.is_zero():
        return px * py

    def deriv(t, analytic):
        if not (abs(t) < 1):
            return acb(arb.nan())
        u = 1 - t * t
        return (-(x * x - 2 * t * x * y + y * y) / (2 * u)).exp() / u.sqrt(analytic=analytic)

    acc = acb.integral(deriv, 0, c, abs_tol=1e-37, rel_tol=1e-28)
    need(acc.is_finite() and acc.imag.contains(0), "integral")
    return px * py + acc.real / (2 * arb.pi())


def direct(q=F(1, 10**7), a=F(9, 20), b=F(1, 6), t=F(1, 2)):
    h = q / 7
    need(0 < a < 1 and 0 < b < 1 and q < t < 1, "domain")
    A = num(a)
    B = num(b)
    S = (1 - A * A).sqrt()
    T = (1 - B * B).sqrt()
    pair = A * B - S * T
    need(pair < 0, "opposed residuals")
    # Relevant right endpoints of the p bins.
    g = [j * h for j in range(1, 8)]
    ends = [g + [t, F(1)], g + [F(1)], g + [F(1)]]
    probs = [[num(u) for u in seq] for seq in ends]
    z = [[quantile(p) for p in row[:-1]] for row in probs]

    @lru_cache(None)
    def C(i, j, k):
        if min(i, j, k) < 0:
            return arb(0)
        u, v, w = probs[0][i], probs[1][j], probs[2][k]
        if j == 7 and k == 7:
            return u
        if i == 8 and k == 7:
            return v
        if i == 8 and j == 7:
            return w
        if j == 7:
            return bivar(u, w, z[0][i], z[2][k], B)
        if k == 7:
            return bivar(u, v, z[0][i], z[1][j], A)
        if i == 8:
            return bivar(v, w, z[1][j], z[2][k], pair)
        y, s = z[1][j], z[2][k]
        top = (T * y + S * s) / (A * T + B * S)
        X = top.min(z[0][i])
        p = cdf(X)
        return bivar(p, v, X, y, A) + bivar(p, w, X, s, B) - p

    total = arb(0)
    mass = arb(0)
    cnt = 0
    for i, j, k in product(range(9), range(8), range(8)):
        u, v, w = ends[0][i], ends[1][j], ends[2][k]
        true = [u, u, v, v, w]
        p = true + [
            2 * h if u > t else (4 * h if u > 2 * h else F(1)),
            4 * h if v > 2 * h else F(1),
        ]
        # Count indicators for each possible BH cutoff instead of sorting.
        r = max(s for s in range(8) if sum(x <= h * s for x in p) >= s)
        f = F(sum(x <= h * r for x in true), max(r, 1))
        cell = sum(
            (-1) ** (e + d + c) * C(i - e, j - d, k - c) for e, d, c in product(range(2), repeat=3)
        )
        need(cell.is_finite() and not cell < 0, ("cell", i, j, k))
        total += num(f) * cell
        mass += cell
        cnt += 1
    need(mass.contains(1), "total mass")
    print("PASS rank-two model / direct integration:", cnt, "cells. Total mass", mass.str(18))
    print("rho(V latent,W latent):", pair.str(16))
    print("FDR:", total.str(22), "FDR/q:", (total / num(q)).str(22), flush=True)
    return total / num(q)


if __name__ == "__main__":
    value = direct()
    need(value > num(F("1.00016")) and value > num(1 + 21 * F(1, 10**7)), "direct separation")
    print("PASS direct separation.")
    regular = direct(F(1, 20))
    need(num(F("0.92026")) < regular < num(F("0.92027")), "ordinary level comparison")
    print("PASS: the same rule at q=0.05 gives FDR below q.")

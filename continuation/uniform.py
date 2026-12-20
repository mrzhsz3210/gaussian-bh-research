"""A dimension-free one-sided Simes upper bound. See uniform.md.

Arb verifies the constants only. In particular it does not prove the
Gaussian isoperimetric inequality, Wei's Theorem 2.1, the first-passage
reduction or the derivative comparison. All decimal inputs are rational.
"""

import sys
from fractions import Fraction as F

from flint import arb, ctx

from global_bound import ceil, density, real, tail

P = F(1, 500)
CLIPPED = F(9, 5000)
TARGETS = {P: F(4654, 1000), CLIPPED: F(4434, 1000)}


def show(label, value, unit=10**9):
    assert value.is_finite()
    print(label, -ceil(-value, unit), ceil(value, unit))


def constants():
    a, b, c = real(F(1, 3)), arb(2), real(F(46, 100))
    w, tau = real(F(59, 100)), real(F(104, 1000))
    d, f = real(F(155, 100)), real(F(61, 100))
    R, z = real(F(47, 10)), real(F(22, 10))
    v, beta = (1 - c) / b, b / c
    assert 0 < a < 1 < b < beta
    assert 0 < c < 1 and 0 < v < 1 and c < 1 - v
    assert 0 < w < 1 and 0 < tau < 1 - w
    assert 0 < f < 1 and d > 0 and z > 1 and R > 0
    e = arb(1).exp()
    pmin = c * (beta * (v - 1)).exp()
    assert beta * pmin < 1
    # Integral of the raw score against exp(-s) ds and two convex majorants.
    B = (
        c * v.exp() / (beta - 1)
        + (c + b) * v.exp()
        - (1 + b)
        + 1
        + a / (1 - a) * (-1 / a).exp()
    )
    C0 = e * (1 + pmin * beta / (beta - 1)) + a**2 / (1 - a) * (-1 / a).exp()
    C = c * (v - 1 / beta).exp() * beta**2 / (beta - 1)
    C += a**2 * (-2 / a).exp() / (1 - a)
    delta = d - (1 + beta * d).log() / beta
    h = d + 1 / beta
    assert 0 < delta < d < h
    kappa = density(z) / (z * tail(z))
    gamma = tau * (f * h / R) ** 2 / kappa
    span = (1 + 1 / (a * gamma)).log()
    D = 2 * C0 * delta.exp() / ((1 - f) * tau)
    for label, val in [
        ("B", B),
        ("C0", C0),
        ("C", C),
        ("delta", delta),
        ("kappa", kappa),
        ("gamma", gamma),
        ("span", span),
        ("D", D),
    ]:
        show(label, val)
    for endpoint, target in TARGETS.items():
        p = real(endpoint)
        print("endpoint", endpoint, "target", target)
        assert p * v.exp() < tail(z)
        low = c * (p * v.exp() / tail(z)) ** beta
        assert 1 - w - tau - low > 0
        assert 0 < D * p < 1
        inv = arb(2).sqrt() * (2 * D * p).erfcinv()
        assert tail(inv).overlaps(D * p)
        exc = tail(R + inv) / p
        threshold = beta / (2 * C * p)
        assert threshold > 1
        drift = 2 * C * (2 + threshold.log())
        upper = exc + B * (1 + p * span * drift / w) / (1 - w / 2 - tau - low)
        for label, val in [
            ("low", low),
            ("exception/q", exc),
            ("threshold", threshold),
            ("drift", drift),
            ("all-null/q upper", upper),
        ]:
            show(label, val)
        assert upper < real(target)
    return B, C0, C


def primitive_test(B, C0, C):
    # Independently integrate piecewise formulas via the antiderivative
    # of (u+v*s) exp(d*s). None of the endpoints are sampled floats.
    pos = arb.pos_inf()
    neg = -pos

    def integrate(ell, r, u, v, d):
        def fun(x):
            if x.is_finite():
                return (d * x).exp() * (u + v * x - v / d) / d
            assert (x > 0 and d < 0) or (x < 0 and d > 0)
            return arb(0)

        return fun(r) - fun(ell)

    a, b, c = arb(1) / 3, arb(2), arb(23) / 50
    beta = b / c
    v = (1 - c) / b
    e = arb(1).exp()
    z = arb(0)
    g = c * (beta * v).exp()
    score_mass = integrate(neg, -v, g, z, beta - 1)
    score_mass += integrate(-v, z, arb(1), b, -arb(1))
    score_mass += integrate(z, 1 / a, arb(1), z, -arb(1))
    score_mass += integrate(1 / a, pos, 1 / e, z, a - 1)
    J = integrate(neg, -arb(1), g, z, beta - 1)
    J += integrate(-arb(1), pos, g * (-beta).exp() + 1, arb(1), -arb(1))
    J += integrate(1 / a, pos, 1 / e, z, a - 1)
    J += integrate(1 / a, pos, z, -a, -arb(1))
    H = integrate(neg, 1 / beta - v, g / e, z, beta - 1)
    H += integrate(1 / beta - v, pos, b * v, b, -arb(1))
    H += integrate(2 / a, pos, 1 / (e * e), z, a - 1)
    H += integrate(2 / a, pos, arb(1), -a, -arb(1))
    for x, y in [(score_mass, B), (J, C0), (H, C)]:
        assert x.overlaps(y) and abs(x - y) < arb("1e-24")
    print("PASS separate primitives for B, C0 and C at zero allowance")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    ctx.prec = 224 if "--fine" in sys.argv else 128
    print("Arb bits", ctx.prec, "interval endpoints in units 1e-9")
    primitive_test(*constants())
    print("PASS all-dimensional constants for both endpoints")

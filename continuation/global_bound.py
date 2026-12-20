"""Certified upper bound for the one-sided Gaussian Simes probability.

See global.md. Only python-flint and the standard library are needed.
Each argument p denotes a rational upper endpoint, not a float.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement

from flint import acb, arb, ctx


def real(x):
    return arb(x.numerator) / x.denominator


def tail(x):
    return (x / arb(2).sqrt()).erfc() / 2


def density(x):
    return (-x * x / 2).exp() / (2 * arb.pi()).sqrt()


def quantile(p):
    return arb(2).sqrt() * (2 * real(p)).erfcinv()


def ceil(v, scale):
    # An exact integer rounded upward from the upper endpoint of the ball.
    return int((v * scale).upper().ceil().unique_fmpz())


def optimum(n, ell, p):
    """Positive magnitude of the optimal negative correlation."""
    z, x = quantile(p / n), quantile(p * ell / n)
    e = 2 * arb(ell).log()
    d = (z - x) * x
    u = e - (z - x) * (z + x)
    assert u > 0
    r = u / ((d * d + e * u).sqrt() + d)
    assert 0 < r < 1
    return r


def integral(n, ell, p, r):
    """Integral of the rank-l weight by the bivariate corner derivative."""
    x, z = quantile(p * ell / n), quantile(p / n)

    def derivative(s, analytic):
        den = 1 - s * s
        v = ell * (-(z - x) * (z + x + 2 * s * x) / (2 * den)).exp() - 1
        return (-x * x / (1 - s)).exp() * v / den.sqrt(analytic=analytic)

    v = acb.integral(derivative, 0, r) / (2 * arb.pi() * real(p * ell / n))
    assert v.is_finite() and v.imag.contains(0)
    return v.real


@lru_cache(None)
def best(n, ell, p, prec):
    assert prec == ctx.prec and 2 <= ell <= n
    return integral(n, ell, p, optimum(n, ell, p))


def orientation(n, p, a, b):
    """Upper bound for the extra-neighbour probability, averaged over the
    two orientations of a pair. Uses a rectangular enclosure and exact
    masses for the distance variable, including the unbounded last panel.
    """
    t, z = quantile(p), quantile(p / n)
    assert t > 1 and z - t < 4

    def excess(x):
        return density(x) - x * tail(x)

    base = excess(t) / real(p)
    mass = z - t + n * excess(z) / real(p) - base
    assert mass > 0

    def remainder(y):
        if t + y < z:
            return mass - y + base - excess(t + y) / real(p)
        assert t + y > z
        return (n - 1) * excess(t + y) / real(p)

    panels = []
    last = mass
    for ell in range(1, b + 1):
        y = arb(4 * ell) / b
        new = remainder(y)
        panels.append((y / arb(2).sqrt(), last - new))
        assert last > new > 0
        last = new
    upper = arb(0)
    for j in range(a):
        d = arb(j + 1) / a
        sigma = (1 - (arb(j) / a) ** 2).sqrt()
        total = last  # weight 1 above y=4
        for y, weight in panels:
            v = d * y
            if v < t:
                total += weight * (tail((t - v) / sigma) + tail((t + v) / sigma)) / 2
            else:
                total += weight
        upper = upper.max(total / mass)
    return F(ceil(upper, 10**9), 10**9)


def triangle(n, p, m):
    """Negative triangles. Clamp each argument above the peak cell.
    All comparisons after rounding the two one-sided tables use integers.
    """
    W = best(n, n, p, ctx.prec)
    r = optimum(n, n, p)
    t = quantile(p)
    J = ceil(r, m)
    assert 1 <= J < m and arb(J - 1) / m < r <= arb(J) / m
    scale = 10**9
    w = [ceil(integral(n, n, p, arb(k + 1) / m) / W, scale) for k in range(J - 1)]
    w += [scale, scale]
    assert min(w) >= 0 and max(w) <= scale
    prob = [
        [ceil(tail(t * (1 + arb(s) / (m - i))), scale) for s in range(2 * J + 1)]
        for i in range(J + 1)
    ]
    v = 0
    for i, j, k in combinations_with_replacement(range(J + 1), 3):
        v = max(
            v, w[i] * prob[i][j + k] + w[j] * prob[j][i + k] + w[k] * prob[k][i + j]
        )
    return F(v, 3 * scale * scale)


def constants(n, p, fine=False):
    assert __debug__ and isinstance(p, F) and 0 < p < F(1, 2)
    assert quantile(p) > 1
    a, b, m = (160, 256, 800) if fine else (64, 100, 400)
    orient = orientation(n, p, a, b)
    tri = triangle(n, p, m)
    assert 0 < tri < p < orient
    return orient, tri


def global_ratio(k, p, orient, tri):
    """A simultaneous bound on s_k(q)/q for 0<q<=p."""
    assert isinstance(p, F) and 3 <= k and quantile(p) > 1
    W = best(k, k, p, ctx.prec)
    scale = 10**13
    delta = min(
        F(-ceil(-(1 - best(k, ell, p, ctx.prec) / W) / (k - ell), scale), scale)
        for ell in range(2, k)
    )
    assert 0 < delta <= F(1, k - 2)
    u = max(orient, delta)
    b = 1 + (k - 2) * (u - delta)
    c = u - tri
    assert c > 0
    vertices = [F(0), F(k, 2), F(k - 1)]
    d0 = (b + c * k) / (4 * c)
    if F(k, 2) < d0 < k - 1:
        vertices.append(d0)
    maximum = max(d * (b - c * max(F(0), 2 * d - k)) for d in vertices)
    return 1 + F(ceil(W, scale), scale) * maximum

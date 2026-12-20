"""Seven-test extension past 1.2e-6. See seven-tiny.md.

All-null direction averaging and an exact mixed witness with interpolation
in the level. No numerical optimization or Monte Carlo input.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise, product

from flint import acb, arb, ctx

from global_bound import ceil, density, quantile, real, tail

LEFT = F(12, 10**7)
RIGHT = F(127, 10**8)
A = F(40097, 100000)
B = F(137666, 1000000)
D = F(6843, 10000)
GLOBAL = F(97, 10**9)
MIXED = F(99, 10**9)


def all_null(fine):
    k = 7
    M = 640 if fine else 320
    p = real(RIGHT)
    t = quantile(RIGHT)
    z = quantile(RIGHT / k)
    x = {j: quantile(RIGHT * j / k) for j in range(2, k)}

    def mass(y):
        def excess(u):
            return density(u) - u * tail(u)

        if t + y < z:
            return z - t - y + (k * excess(z) - excess(t + y)) / p
        assert t + y > z
        return (k - 1) * excess(t + y) / p

    def height(y):
        a = t * (t + y)
        g = 2 / (a - 1 + ((a - 1) ** 2 + 8 * a).sqrt())
        return density(t) * g * (-a * g).exp() / (1 + 2 * g).sqrt()

    def slope(y):
        if y.is_zero():

            def rel(j):
                return k * density(x[j]) / (j * density(t))
        else:

            def f(v, ell):
                u = tail(v + y) * k / (p * ell)
                return (ell * u).min(arb(1)) - u

            def rel(j):
                return f(x[j], j) / f(t, k)

        value = arb(k) / (k - 2)
        for j in range(2, k):
            value = value.min(k * (1 - density(x[j]) * rel(j) / density(t)) / (k - j))
        assert value > 0
        return value

    integral = arb(0)
    discount = arb(0)
    for i in range(M):
        ell = arb(2 * i) / M
        u = arb(2 * i + 2) / M
        w = mass(ell) - mass(u)
        assert w > 0
        integral += w * height(ell)
        discount += w * height(u) * slope(ell)
    integral += mass(arb(2)) * height(arb(2))
    prob = tail((t * t - 2).sqrt()) + mass(arb(2)) / mass(arb(0))
    error = (x[2] / t - 1) * density(arb(1))
    assert t > 4 and error < real(F(14, 1000)) and prob < real(F(1, 10000))
    assert integral < real(F(342, 10**10)) and discount / integral > real(F(111, 100))
    J = F(342, 10**10)
    c = F(111, 100 * k)
    b = c * F(986, 4000)
    a = 1 + F(6, 10000)

    def evaluate(d):
        return J * d * (a - 2 * b * max(0, d - 1) - (c - 2 * b) * max(0, 2 * d - k))

    values = [F(0), F(1), F(k, 2), F(k - 1)]
    for ell, u, h, v in [
        (F(1), F(k, 2), a + 2 * b, 2 * b),
        (F(k, 2), F(k - 1), a + 2 * b + (c - 2 * b) * k, 2 * (c - b)),
    ]:
        if ell < h / (2 * v) < u:
            values.append(h / (2 * v))
    goal = max(map(evaluate, values))
    print(
        "All-null y panels",
        M,
        "J <=",
        integral.str(10),
        "discount mean >=",
        (discount / integral).str(10),
        "orientation <=",
        prob.str(8),
        "two-edge error <=",
        error.str(8),
    )
    print("All-null excess / q upper", float(goal))
    assert goal < GLOBAL


def score(i, j, k, a, b):
    labels = [i, i, j, j, k, a, b]
    r = max([0] + [t for t, x in enumerate(sorted(labels), 1) if x <= t])
    return sum(x <= r for x in labels[:5]) * (420 // max(1, r))


def terms():
    def sig(i):
        return 8 if i <= 2 else 4 if i <= 8 else 2

    data = {}
    for i, j, k in product(range(1, 10), range(1, 10), range(1, 9)):
        a, b = sig(i), sig(j)
        val = score(i, j, k, a, b)
        # The analytic approximation starts from a clipped alternative.
        # At the far end of the uniform interval it may pass already at rank 1.
        for x, y in product([a, 1] if i == 9 else [a], [b, 1] if j == 9 else [b]):
            assert val == score(i, j, k, x, y)
        for u, v, w in product((0, 1), repeat=3):
            if not min(i - u, j - v, k - w):
                continue
            ind = (*sorted((i - u, j - v)), k - w)
            data[ind] = data.get(ind, 0) + (-1) ** (u + v + w) * val
    # Use 0 for an unrestricted variable. For U,V, 8 is the fixed
    # quantile Phi(D). For W, 8 denotes its entire marginal.
    data = {(i % 9, j % 9, k % 8): F(v, 420) for (i, j, k), v in data.items() if v}
    assert all(any(1 <= v <= 7 for v in t) for t in data)
    print("648 mixed states, including rank-one clipping; symmetric terms", len(data))
    return data


def pair(r, s):
    return A if r + s == 1 else B


def curvature(coeffs):
    # Uniform bound for q*abs(FDR''(q)) on the additional band.
    lo = {j: quantile(RIGHT * j / 7) for j in range(1, 8)}
    hi = {j: quantile(LEFT * j / 7) for j in range(1, 8)}
    lo[8] = hi[8] = -real(D)
    m = 1 / lo[7]
    out = arb(0)
    for row, price in coeffs.items():
        for ell, i in enumerate(row):
            if not 1 <= i <= 7:
                continue
            for r, j in enumerate(row):
                if ell == r or not j:
                    continue
                rho = real(pair(ell, r))
                sd = (1 - rho * rho).sqrt()
                gap = (lo[j] - rho * hi[i]).max(rho * lo[i] - hi[j]).max(arb(0)) / sd
                speed = m * (rho + int(j <= 7)) / sd
                out += real(abs(price) * i / 7) * density(gap) * speed
    assert out > 0
    return F(ceil(out, 10**10), 10**10)


def mixed(q, coeffs, fine):
    x = {j: quantile(q * j / 7) for j in range(1, 8)}
    x[8] = -real(D)
    p = {j: real(q * j / 7) for j in range(1, 8)}
    p[0], p[8] = arb(1), tail(x[8])
    a, b = real(A), real(B)
    assert 1 + a > 2 * b * b and 0 < a < 1
    assert real(q) < p[8] < 1 - real(q)

    def face(i, j, k, r, s, t, analytic):
        if not i or not j:
            return 0
        den = 1 - r * r
        X, Y = x[i], x[j]
        d = (-(X**2 + Y**2 - 2 * r * X * Y) / (2 * den)).exp() / den.sqrt(
            analytic=analytic
        )
        if k:
            u = x[k] - ((s - r * t) * X + (t - r * s) * Y) / den
            v = 1 - (s * s + t * t - 2 * r * s * t) / den
            d *= (u / (2 * v).sqrt(analytic=analytic)).erfc() / 2
        return d

    total = arb(0)
    for (i, j, k), price in coeffs.items():
        prob = p[i] * p[j] * p[k]
        if int(bool(i)) + int(bool(j)) + int(bool(k)) >= 2:
            # Straight line vs. a two-segment path in the positive definite cone.
            for start, da, db in [(0, a, 0), (a, 0, b)] if fine else [(0, a, b)]:

                def kernel(y, analytic, start=start, da=da, db=db, i=i, j=j, k=k):
                    r = start + y * da
                    t = y * db
                    return acb(
                        da * face(i, j, k, r, t, t, analytic)
                        + db
                        * (
                            face(i, k, j, t, r, t, analytic)
                            + face(j, k, i, t, r, t, analytic)
                        )
                    )

                part = acb.integral(kernel, 0, 1)
                assert part.is_finite() and part.imag.contains(0)
                prob += part.real / (2 * arb.pi())
        assert prob > 0
        total += real(price) * prob
    assert total.rad() < arb("1e-22")
    return total


def run(fine):
    ctx.prec = 160 if fine else 112
    print("Arb bits", ctx.prec)
    all_null(fine)
    coeffs = terms()
    C = curvature(coeffs)
    print("q times curvature <=", C, flush=True)

    @lru_cache(None)
    def gap(q):
        return mixed(q, coeffs, fine) / real(q) - 1

    print(
        "Endpoint relative excesses", gap(LEFT).str(14), gap(RIGHT).str(14), flush=True
    )

    def verify(ell, r, depth):
        bound = gap(ell).min(gap(r)) - real(C * (r - ell) ** 2 / (8 * ell * ell))
        if bound > real(MIXED):
            print(ell, r, "floor in 1e-12", -ceil(-bound, 10**12), flush=True)
            return [(ell, r)]
        assert depth < 20 and gap(ell) > real(MIXED) and gap(r) > real(MIXED)
        mid = (ell + r) / 2
        return verify(ell, mid, depth + 1) + verify(mid, r, depth + 1)

    N = 3 if fine else 1
    cells = []
    for j in range(N):
        cells += verify(
            LEFT + (RIGHT - LEFT) * j / N, LEFT + (RIGHT - LEFT) * (j + 1) / N, 0
        )
    assert cells[0][0] == LEFT and cells[-1][1] == RIGHT
    assert all(ell < r for ell, r in cells)
    assert all(a[1] == b[0] for a, b in pairwise(cells))
    print(
        "PASS additional interval",
        LEFT,
        RIGHT,
        "cells",
        len(cells),
        "relative gap >",
        MIXED - GLOBAL,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions and either --fine or no arguments.")
    run(bool(sys.argv[1:]))

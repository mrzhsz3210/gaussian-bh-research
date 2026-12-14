"""Independent conditional calculation at K=20 (one-sided) and K=43 (two-sided).
For each gate interval integrate the limiting score on -11 <= x <= 0.
The residuals are equicorrelated with a small negative correlation.
Use a Fourier sum inside a Cauchy-bounded Gauss-Legendre rule.
"""

import argparse
from functools import lru_cache
from itertools import pairwise
from math import comb

from flint import acb, arb, ctx


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def scores(K, c, gate, both):
    # c is 1-based. Mass of a null is 1, even in the complex case.
    # Each term for a last crossing at m uses the tail missing m+1,...,K.
    empty = [1] * (K + 1)
    kept = [1] * (K + 1)
    for m in range(K, 1, -1):
        cm = c[m]
        hit = gate <= m
        left, right = empty[m], kept[m]
        power = 1
        for j in range(m - 1, 0, -1):
            if hit and j < gate:
                kept[j] -= comb(K - j - 1, m - j - 1) * power * left
            power *= cm
            if j >= gate or both:
                empty[j] -= comb(K - j, m - j) * power * left
            if j < gate and not hit and m < K:
                kept[j] -= comb(K - j - 1, m - j) * power * right
    total = 0
    for m in range(1, K + 1):
        if m > 1 and (m >= gate or both):
            term = comb(K - 1, m - 1) * (m - 1) * c[m] ** (m - 1) * empty[m] / m
            total += term * (int(m >= gate) + int(both))
        if m < gate and m < K:
            total += comb(K - 1, m) * c[m] ** m * kept[m]
    return total / (1 + int(both))


@lru_cache(None)
def rule(n, bits):
    return [arb.legendre_p_root(n, i, weight=True) for i in range(n)]


def integrate(K, fine=False):
    bits = (208 if K == 20 else 288) if fine else (160 if K == 20 else 256)
    D, N = (5, 60) if fine else (4, 48)
    ctx.prec = bits
    both = K == 43
    if K == 20:
        d = arb(23) / 5
        b = -arb(231) / 50
        rho = -arb(1) / 25
    elif both:
        d = arb(21) / 4
        b = -arb(1053) / 200
        rho = -arb(9) / 500
    else:
        raise ValueError(K)
    n = K - 1
    lam = 1 + (n - 1) * rho
    require(0 < lam < 1, "positive residual covariance")
    rt = (2 * (1 - rho)).sqrt()
    beta = (-rho / lam).sqrt()
    scale = (1 + n * beta**2).sqrt()
    pi = arb.pi()
    root = (2 * pi).sqrt()
    # Fourier quadrature in the auxiliary frequency.
    freq = []
    for j in range(N + 1):
        t = arb(j) / D
        coef = scale * (1 + int(j > 0)) * (-((scale * t) ** 2) / 2).exp() / (D * root)
        freq.append((acb(0, beta * t / arb(2).sqrt()), coef))
    ratio = (-((2 * pi * D) ** 2) / (2 * scale**2)).exp()
    ferr = 2 * ratio / (1 - ratio) + scale * (arb(N) / D / arb(2).sqrt()).erfc()
    ell = [arb(j).log() / d for j in range(1, K + 1)]

    def compute(x, gate):
        chi = [-(x + t) / rt for t in ell]
        total = arb(0)
        for iw, cf in freq:
            c = [None] + [(z + iw).erfc() / 2 for z in chi]
            total += scores(K, c, gate, both).real * cf
        return total

    def density(x):
        return d * (-d * x - d * d / 2).exp() / K

    edges = [arb(-11)] + [b + offset for offset in ell] + [arb(0)]
    value = arb(0)
    err = arb(0)
    count = 0
    R = arb(1) / 2 if not fine else arb(9) / 20
    for gate, (lo, hi) in enumerate(pairwise(edges), 1):
        require(lo < hi, "gate ordering")
        num = 1
        while hi - lo > arb(3) * num / 8:
            num += 1
        for a in range(num):
            w = (hi - lo) / (2 * num)
            x = lo + (2 * a + 1) * w
            ratio = w / R
            require(0 < ratio < 1, "Cauchy radius")
            maxval = density(x - R) * (n * R**2 / (2 * lam)).exp()
            order = 4
            while True:
                ge = 4 * w * maxval * ratio ** (2 * order) / (1 - ratio)
                if ge < arb(1) / 10**12:
                    break
                order += 1
                require(order < 128, "quadrature order")
            for node, weight in rule(order, bits):
                at = x + w * node
                wt = weight * w * density(at)
                require(wt > 0, "positive quadrature")
                value += wt * compute(at, gate)
                err += wt * ferr
            err += ge
            count += order
    enclosure = (value - err).union(value + err)
    print("K", K, "bits", bits, "frequency denominator", D, "outer nodes", count)
    print("Error bound", err.str(7), "proxy integral", enclosure.str(17), flush=True)
    require(value.is_finite() and err < arb(1) / 10**7, "enclosure")
    target = arb(100070) / 100000 if K == 20 else arb(100018) / 100000
    require(arb(101) / 100 > enclosure > target, "truncated proxy")
    # See small-level.md for the finite-level transfer. All losses in units of q.
    transfer = (1000 * arb(101) / 100 + 396 * n * K + 1) / arb(10) ** 10
    need_ratio = arb(10006) / 10000 if K == 20 else arb(10001) / 10000
    require(target - transfer > need_ratio, "finite-level margin")
    if K == 20:
        require(
            1 + comb(K, 2) * K * (-(arb(10) ** 10) / 2).exp() < need_ratio, "global-null cap"
        )
    print("PASS", K, "finite transfer, conditional on the comparison in small-level.md")
    return enclosure


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("K", type=int, choices=[20, 43])
    parser.add_argument("--fine", action="store_true")
    args = parser.parse_args()
    integrate(args.K, args.fine)

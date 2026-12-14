"""A simultaneous lower bound over the level band in the six-test report."""

from fractions import Fraction as F

from check_six_null import crossing, need
from flint import acb, arb, ctx


def ball(x):
    return arb(x.numerator) / x.denominator


def grid(d, N, width):
    rho = -arb(68207) / 500000
    scale = (1 - rho).sqrt()
    beta = (-rho / (1 + 5 * rho)).sqrt()
    gamma = (1 + 6 * beta**2).sqrt()
    rt = arb(2).sqrt()
    normal = (2 * arb.pi()).sqrt()
    ratio = (-2 * (arb.pi() * d / gamma) ** 2).exp()
    err = 2 * ratio / (1 - ratio) + gamma * (arb(N) / (d * rt)).erfc()
    table = []
    for j in range(N + 1):
        t = arb(j) / d
        w = t * beta
        mass = (-w * w / 2).exp()
        factor = gamma * (1 + int(j > 0)) * (-t * t / 2).exp() / (normal * d)
        table.append((w, mass, factor))
    a, b = F(499, 10000), F(50117, 1000000)
    excess = arb(1)
    for i in range(width):
        left = ball(a + (b - a) * i / width)
        right = ball(a + (b - a) * (i + 1) / width)
        cuts = [(left * m / 3).erfcinv() * rt / scale for m in range(1, 7)]
        val = arb(0)
        for w, mass, factor in table:
            cdf = [mass * (acb(z, w) / rt).erfc() / 2 for z in cuts]
            val += factor * crossing(cdf, mass).real
        # The global-null crossing probability increases with q.
        excess = excess.min(val - err - right)
    print(
        "Grid",
        d,
        N,
        "level panels",
        width,
        "least left probability minus right level",
        excess.str(12),
    )
    need(excess > arb(144) / 10**6, "uniform global-null gap")


def main():
    ctx.prec = 160
    grid(5, 55, 512)
    grid(6, 72, 640)
    print("PASS six all-null tests, p(q) > q+0.000144 for every 0.049900 <= q <= 0.050117.")
    print("No mixed-case estimate is used.")


if __name__ == "__main__":
    main()

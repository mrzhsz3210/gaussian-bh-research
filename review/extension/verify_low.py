from fractions import Fraction as F
from math import comb

from flint import arb
from low_tools import NORM, ball, density, extra, require, z

from verify_envelope import UNIT, discrete_bound, table


def costs(k, n, q, dd):
    h = q / k
    delta = ball(dd)
    m = k - n
    z0 = -z(ball(q))
    zh = -z(ball(h))
    small = arb(1) / 25
    require(
        z0 * z0 > arb(5) / 2
        and z0 > 0
        and (-small.log() - 1 + small) < arb(5) * (1 - small) ** 2 / 2,
        "logdet",
    )
    D = arb(1) / 49 + delta
    require(D < arb(1) / 2 and 0 <= dd and n * dd < 1, "domain")
    C = (-z0 * z0 / (2 * D)).exp() / ball(h)

    def scalar(s):
        a = ball(h ** (s - 1) * extra(s, m))
        return a * (comb(s, 2) * (zh * zh * delta + 5 * delta * delta / 2)).exp()

    mult = sum(comb(n, s) * scalar(s).max(C) for s in range(2, n + 1))
    if dd == 0:
        return mult, arb(0)
    Z = -z(ball((m + 1) * h))
    shift = arb(0)
    for p in range(32):
        a, b = F(p, 32), F(p + 1, 32)
        diff = (density(ball(b * h)) - (density(ball(a * h)) if p else 0)) / ball(h) - Z / 32
        for j in range(m + 2, k + 1):
            slope = (-z(ball(j * h)) + delta * z(ball(a * h))).max(arb(0)) if p else arb(0)
            shift += diff * (-slope * slope / 2).exp() / NORM
    shift *= n * (n - 1) * m * delta / ((m + 1) * (1 - delta * delta).sqrt())
    return mult, shift


DELTA = {
    (5, 3): "0.075",
    (5, 4): "0.070",
    (6, 3): "0.020",
    (6, 4): "0.024",
    (6, 5): "0.030",
    (7, 4): "0.001",
    (7, 5): "0.005",
    (7, 6): "0.010",
}


def run(k, n, M=64, B=4096):
    q = F(1, 20)
    m = k - n
    delta = F(DELTA[k, n])
    require(1 <= m <= 3 and n >= 3 and 1 <= M <= 200 and B > 0, "domain")
    rows = table(m, q / k, M)
    dp = discrete_bound(n, m, q / k, rows, B, delta, True)
    for d in (F(0), delta):
        gain = F(int(dp[int(B * (1 + (n - 1) * d))]), UNIT)
        mult, shift = costs(k, n, q, d)
        val = (ball(n + m * gain) + mult + shift) / k
        print(
            k,
            n,
            "delta",
            d,
            "per alternative",
            gain,
            "multiple",
            mult.str(10),
            "shift",
            shift.str(10),
            "FDR/q <=",
            val.str(12),
            flush=True,
        )
        require(val < 1, ("inconclusive", k, n, d, val))
    print("PASS K", k, "n", n, "M", M, "B", B, "knots", len(rows), flush=True)


if __name__ == "__main__":
    for k, n in DELTA:
        run(k, n)
    print("PASS all small-level cases for 0 < q <= 0.05.")

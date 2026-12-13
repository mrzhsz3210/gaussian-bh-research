"""Arithmetic details of pages 3, 5, and 15. See the text for the analytic arguments.
Also performs a direct test with exact rational approximations to the moving parameters.
"""

from fractions import Fraction as F

from flint import arb, ctx

from direct_seven import cdf, direct, need, num, quantile

ctx.prec = 192
A = arb
Q0 = F(1, 10**7)


def phi(x):
    return (-x * x / 2).exp() / (2 * A.pi()).sqrt()


def scalar():
    # Page 3, z >= 10. Lower-order ratios are monotone beyond z=10.
    x = A(10)
    need(A(2).log() < 1 - 1 / (2 * x * x) and A(7).log() < 2 - 2 / (x * x), "Mills cutoffs")
    need(28 * A(70).sqrt() * A.pi().sqrt() * A(1).exp() < 1200, "gain denominator")
    a = A(9) / 20
    d1 = a * a / (2 * (1 - a * a)) * (1 - 1 / (x * x)) ** 2
    d2 = (1 - a) / (2 * (1 + a)) * (1 - 2 / (x * x)) ** 2
    need(d1 > A(12) / 100 and d2 > A(18) / 100, "fixed exponential rates")
    gain = (-x * x / 70).exp() / (1200 * x)
    cost = A(2) / 21 * A(-12).exp() + 6 * A(-18).exp() + 147 * A(-50).exp()
    need(gain > A(1) / 100000 and cost < A(1) / 10**6, "fixed proof at z=10")
    print(
        "Fixed parameters, z=10. Gain lower bound", gain.str(13), "cost upper bound", cost.str(13)
    )
    # Page 5, log-derivative constants for positive bivariate correlations.
    need(1 - A(34) * 25 / (35 * 26) < A(1) / 10 and A(81) * 25 / (319 * 26) > A(1) / 5, "rates")
    need(1 + A(3).log() / 25 < A(105) / 100, "quantile ratios")
    for rho in (a, A(1) / 6):
        need(rho * A(105) * 104 / 10000 < 1, "positive coefficients")
        need(2 * (1 - A(105) * rho / 100) / (A(104) / 100 * (1 - rho**2)) > A(6) / 5, "joint rate")
    # Page 15. For b=1-60/z^2, b/sqrt(60(1+b)) increases on [0.4,1].
    k0 = (A(2) / 5) / A(84).sqrt()
    k1 = 1 / A(120).sqrt()
    need(k0 > A(43) / 1000 and k1 < A(92) / 1000, "slope interval")
    need(A(16).log() < A(28) / 10 and A(28) * 92 / 10000 < A(26) / 100, "central range")
    need(1 + A(28) / 1000 + A(1) / 99 < A(104) / 100, "hazard upper")
    need(phi(A(26) / 100) > A(38) / 100, "density lower")
    t = A(1) / 16
    j = 2 * A(2).log() - (1 + t) * (1 + t).log() + t * t.log()
    need(j > A(114) / 100, "log integral")
    lower = F("0.38") * F("0.043") * F("1.14") / (14 * F("1.04"))
    need(lower > F("0.00127"), "moving gain")
    # If c=32 or 60, (1-2/z^2)^2 >= 1-c/(2 z^2) by direct expansion.
    # Consequently x_q sqrt((1-r)/(1+r)) >= sqrt(c/2) for r<=1-c/z^2.
    need(all(c >= 8 for c in (32, 60)) and 60 - 32 - 1 == 27, "pair exponents")
    upper = (
        sum(f * phi(s) / s for f, s in [(A(2) / 21, A(27) / 8), (A(4), A(4)), (A(8), A(5))])
        + 147 * A(-50).exp()
    )
    need(upper < A(18) / 10**5 and num(lower) - upper > A(1) / 1000, "moving margin")
    y = (7 * phi(x) / (x + 1 / x) / num(Q0)) ** (A(1) / 10)
    need(y > A(29) / 1000, "ranges meet")
    for w in (F(29, 1000), F(1)):
        need(725 * w - 697 * w * w > 20, "concavity endpoints")
    print("Moving parameters. Gain >", num(lower).str(12), "cost <", upper.str(12))
    print("PASS scalar checks for the analytic margin and the joined interval.")
    limit = A(38) * 114 / (10000 * 14 * A(120).sqrt())
    need(limit > A(282) / 10**5 and limit - upper > A(26) / 10000, "liminf constant")
    print("PASS limiting lower-bound arithmetic from seven-short.md.")


def example():
    # Exactly specified, slightly rounded witness; it is not needed in the proof.
    q = F(1, 10**24)
    z = -quantile(num(q / 7))
    a, b = 1 - 32 / z**2, 1 - 60 / z**2
    t = cdf(-b * z)

    def down(x):
        return F(int((x * 10**18).floor().unique_fmpz()), 10**18)

    params = list(map(down, (a, b, t)))
    print("Illustration only. q=1e-24; a,b,T rounded down to 18 decimals:", *params)
    ratio = direct(q, *params)
    need(ratio > num(1 + F(1, 1000) + 21 * q), "rounded witness")
    print("PASS direct check of the moving-parameter example.")


if __name__ == "__main__":
    scalar()
    example()

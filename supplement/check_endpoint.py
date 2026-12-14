"""Independent floating-point check of the endpoint used in seven_synthesis.md.

Run with Python 3 + SciPy. The script does not load any archived programs.
It uses real conditional Gaussian integrals on a half-line rather than
the published monotone rectangle sums. Quadrature errors are heuristic.
Only the final rational comparisons use exact arithmetic.
"""
from fractions import Fraction as F
from math import exp, pi, sqrt
from scipy.integrate import quad
from scipy.special import ndtr, ndtri


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def endpoint(q):
    """Return D, L, pair cost, B0, E and total estimated quadrature error.
    All outputs are divided by 1e-6 (i.e. in millionths of FDR/q).
    """
    a, b, h = 9/20, 1/6, q/7
    scale = 1e6 / (q * sqrt(2*pi))
    errors = []

    def scaled(i, j, rho):
        # For integer j compute the lower rectangle Pr(P <= ih, P' <= jh).
        # For j=None compute Pr(P <= ih, P' > 1/2). Both are scaled by 1e6/q.
        # Conditional on X=-x, P' is the normal CDF of -rho*x + sd*Z.
        lower = -ndtri(i*h)
        z = 0.0 if j is None else ndtri(j*h)
        sd = sqrt(1-rho*rho)

        def integrand(x):
            t = (z + rho*x) / sd
            return scale * exp(-x*x/2) * ndtr(-t if j is None else t)

        value, err = quad(integrand, lower, float('inf'),
                          epsabs=1e-10, epsrel=2e-13, limit=200)
        errors.append(err)
        return value

    # Use the complementary event directly to avoid subtracting
    # two probabilities of order h before rescaling.
    D = scaled(2, None, b)/2 - scaled(1, None, b)
    L = scaled(2, None, a)/3
    pair = (2*scaled(2, 5, a)/5 + scaled(2, 6, a)/3
            + scaled(4, 6, a)/3)
    B0 = 2*scaled(7, 7, b) + 23*q*1e6
    E = L + pair + B0
    return D, L, pair, B0, E, sum(errors)


def exact_extension():
    # These rational checks are conditional on the endpoint inequalities
    # of the original interval proof. They do not certify the integrals.
    r = F(11, 10)
    rho = F(9, 20)
    exponent = 1 - 2*rho*(F(25, 26)-rho)/(1-rho**2)
    check(exponent == F(1753, 4147) < F(423, 1000), "copula exponent")
    check(F(81, 319)+F(1, 25) < F(423, 1000), "leak exponent")
    check(F(5, 78)*F(4, 11)**13 > F(11, 10**8), "Mills comparison")
    check(F(10025, 10000)**35 < r, "lower multiplier")
    check(F(10413, 10000)**1000 > r**423, "upper multiplier")
    check(725*F(10025, 10000) > 681*F(10413, 10000)+16*r, "comparison")
    print("PASS exact rational comparisons conditional on endpoint bounds")


def main():
    print("Units: millionths of FDR/q, except q itself")
    for q in [1e-7, 1.1e-7]:
        D, L, pair, B0, E, err = endpoint(q)
        print(f"q={q:.3g}  D={D:.9f}  L={L:.9f}  pair={pair:.9f}"
              f"  B0={B0:.9f}  E={E:.9f}  D-E={D-E:.9f}")
        print(f"  Sum of QUADPACK error estimates: {err:.3g}")
        check(err < 1e-5, "inspect quadrature error estimates")
        if q == 1e-7:
            check(D > 725 and E < 697 and B0 < 16, "archived endpoint")
        check(D > E, "expected positive numerical difference")
    print("PASS floating-point cross-check only; no rigorous probability bounds")
    exact_extension()


if __name__ == "__main__":
    main()

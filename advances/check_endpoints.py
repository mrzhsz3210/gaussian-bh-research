"""Second route to the December 2026 endpoint comparisons.

Use conditional integration in a real Gaussian coordinate on a finite
interval, with a separate Mills tail bound. Check against Plackett's formula.
The interval proof and the model definitions are in the accompanying notes.
"""
from fractions import Fraction as F
from pathlib import Path
import sys

from flint import arb, acb, ctx

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'review'/'extension'))
from direct_seven import bivar
from verify_seven import model_check
import verify_seven as bins

ctx.prec = 224
RT = arb(2).sqrt()
PI = arb.pi()
SQ = (2*PI).sqrt()


def check(statement, what):
    if not statement:
        raise ArithmeticError(what)


def num(x):
    return arb(x.numerator)/x.denominator


def xcut(p):
    return RT*(2*p).erfcinv()


def phi_tail(x):
    return (x/RT).erfc()/2


def joint(u, v, rho):
    # U=Phi(-X), V=Phi(-Y). The upper endpoint R=18 is fixed.
    lo, z = xcut(u), xcut(v)
    sd = (1-rho*rho).sqrt()
    R = arb(18)
    check(lo > 0 and lo < R and sd > 0, "integration range")

    def kernel(x, analytic):
        # Both factors are entire. No branch or endpoint singularity.
        return (-x*x/2).exp()*((z-rho*x)/(RT*sd)).erfc()/(2*SQ)

    mid = acb.integral(kernel, lo, R, rel_tol=1e-35, abs_tol=1e-65)
    check(mid.is_finite() and mid.imag.contains(0), "conditional enclosure")
    tail = (-R*R/2).exp()/(R*SQ)
    interval = mid.real.union(mid.real+tail)
    second = bivar(u, v, -lo, -z, rho)
    check(interval.overlaps(second), "conditional and Plackett enclosures are disjoint")
    return interval


def slopes():
    x, a, b = F(49, 10), F(2, 5), F(1, 8)
    check(phi_tail(num(x)) > num(F(3, 10**7)), "x_q > 4.9")
    check(0 < -xcut(num(F(7, 10))) < num(F(3, 5)), "0<c<0.6")
    lam = 1+1/x**2
    check(lam < F(1042, 1000), "hazard factor")
    check(1+arb(3).log()/num(x*x) < num(F(105, 100)), "quantile ratio")
    check(2/((1+a)*lam) > F(4, 3), "diagonal log-slope")
    check(F(131, 100)**3 < F(9, 4), "power for the Cauchy bound")
    check((F(2, 3)*F(131, 100)-1) > -F(13, 100), "coefficient 0.13")
    check(F(2, 5)-F(2, 5)/15 == F(28, 75), "coefficient 28/75")
    gain = 1-F(62, 63)/lam+F(8, 63)*F(3, 5)/x
    leak = F(4, 21)/lam
    check(gain < F(3, 40) < F(1, 6) < leak, "gain and leakage slope")
    for rho in (a, b):
        check(F(105, 100)*F(1042, 1000)*rho < 1, "positive coefficients")
        check(2*(1-F(105, 100)*rho)/(F(1042, 1000)*(1-rho*rho)) > F(7, 6),
              "joint log-slope")
    print("PASS x >= 4.9, coefficient comparisons, gain exponent 3/40, cost exponent 1/6")


def seven(q, lower, upper):
    # Local copies of the original grid checker use the new h, T, a and b.
    bins.Q, bins.H, bins.T = q, q/7, F(7, 10)
    bins.R, bins.S = F(2, 5), F(1, 8)
    model_check()
    h, gate, a, b = map(num, [q/7, bins.T, bins.R, bins.S])
    Q = num(q)
    gain = (joint(h, gate, b)-joint(2*h, gate, b)/2)/Q
    leak = (2*h-joint(2*h, gate, a))/(3*Q)
    cost = leak+(28*joint(2*h, 5*h, a)/75+joint(2*h, 6*h, a)/3
                 +13*joint(4*h, 6*h, a)/100+2*joint(Q, Q, b))/Q+27*Q
    print("q", q, "D x 10^6", (10**6*gain).str(19), "E x 10^6", (10**6*cost).str(19))
    check(gain*10**6 > num(lower) > num(upper) > cost*10**6, "endpoint margin")
    print("PASS two integrations per probability, strict endpoint inequalities")


def shift():
    z = arb(10)
    h = phi_tail(z)
    q = 45*h
    a = (arb(51)/100).sqrt()
    # g=Pr(Z<=az | X_i=-x), written without forming 1-Phi(az)
    # by using the equivalent event Phi(Z)<=Phi(az).
    p = phi_tail(-a*z)
    gain = (joint(2*h, p, -a)/2-joint(h, p, -a))/h
    cost = 44*43*joint(2*h, q, a*a)/h
    ratio = (44*(1+gain)-cost)/45
    print("K=45  q", q.str(17), "mu", (a*z+xcut(2*h)).str(16))
    print("G", gain.str(15), "ordered pair cost / h", cost.str(15),
          "FDR / q lower bound", ratio.str(19))
    check(ratio > num(F("1.00473")) > 1+990*q, "Gaussian mean-shift witness")
    check(5*(2*arb(2).log()-arb(1)/2)/SQ > num(F("1.7")), "varying dimension margin")
    print("PASS conditional-integral checks for a Gaussian mean shift")


def main():
    slopes()
    seven(F(1, 4_000_000), F(416), F(392))
    seven(F(3, 10**7), F('421.1'), F('420.6'))
    check(7*phi_tail(arb(10)) > num(F(3, 10**7*10**17)), "common overlap")
    t = arb(1)/(10**17)
    for l, u, goal in [(416, 392, 20), (F('421.1'), F('420.6'), F('0.5'))]:
        check(num(l)*t**(arb(3)/40)-num(u)*t**(arb(1)/6) > num(goal),
              "lower endpoint of concave comparison")
        check(l-u >= goal, "upper endpoint of concave comparison")
    print("PASS joins to moving-parameter proof, conditional on its analytic estimates")
    shift()


if __name__ == '__main__':
    main()

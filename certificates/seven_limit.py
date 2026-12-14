"""Small-level lower bound for the symmetric seven-test construction.
The overlap is integrated in its normal threshold, not in the probability.
"""
from fractions import Fraction as F
from flint import arb, acb, ctx
from seven_sym import real, finite, TRUTH, upper_tail as Q

ALPHA, BETA, LOG_C = F(33, 5), F(907, 100), F(2119, 50)


def check():
    ctx.prec = 192
    alpha, beta, d = map(real, [ALPHA, BETA, LOG_C])
    assert d.exp() > 7 and 0 < alpha < 2*beta
    p = finite()
    def mass(i, j, r):
        log = (arb(i)/j).log()/r
        return i*Q(r/2+log)+j*Q(r/2-log)
    correction = sum(real(w)*mass(i, j, alpha) for (i, j), w in TRUTH.items())
    correction -= 2*sum(real(w)*mass(i, j, beta) for (i, j), w in p.items())
    penalty = 2*(2-mass(2, d.exp(), alpha))/3
    rho = 1-alpha**2/(2*beta**2)
    assert 0 < rho < 1
    slope = ((1-rho)/(2*(1+rho))).sqrt()
    shift = d-beta**2/2
    root = (2*arb.pi()).sqrt()
    cuts = [(shift-arb(t).log())/beta for t in (3, 2, 1)] + [arb(14)]
    assert all(x < y for x, y in zip(cuts, cuts[1:]))
    def contribution(y, j):
        t = (shift-beta*y).exp()
        k = [0, 2-t, t][j]
        g = [t/3-1, 1-2*t/3, t/3][j]
        return (k-g*(slope*y).erfc())*(-y*y/2).exp()/root
    analytic = arb(0)
    by_panels = arb(0)
    n = 16384
    for j, (l, r) in enumerate(zip(cuts, cuts[1:])):
        value = acb.integral(lambda y, analytic: contribution(y, j), l, r)
        assert value.is_finite() and value.imag.contains(0)
        analytic += value.real
        stop = min(r, cuts[2]+2)
        width = (stop-l)/n
        by_panels += width*sum(contribution((l+i*width).union(l+(i+1)*width), j) for i in range(n))
    # For y > y(1), k=t and g=t/3 with t>0 and erfc in [0,2].
    # Both truncated integrals are lower bounds without a tail charge.
    for name, val in [("Analytic integral", analytic), ("Real panels", by_panels)]:
        lower = (val-penalty+correction)/7
        print(name, "gain", val.str(16), "normalized bound", lower.str(16))
        assert lower > arb("0.00629")
    print("PASS small-level liminf strictly above 0.00629 by both lower bounds")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    check()


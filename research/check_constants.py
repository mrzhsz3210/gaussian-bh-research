"""Rigorous bounds used in nonpositive.md, tied.md and asymptotic.md."""
from fractions import Fraction as F
from flint import arb, ctx

ctx.prec = 120
SQRT2 = arb(2).sqrt()
SQRT2PI = (2 * arb.pi()).sqrt()


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def z(p):
    return SQRT2 * (2*p - 1).erfinv()


def phi(x):
    return (-x*x/2).exp() / SQRT2PI


def kappa(a):
    return (2*phi(z(a)) - phi(z(2*a))) / (a*SQRT2PI)


def nonpositive():
    c, low = arb("0.285"), arb("0.38")
    require(arb("1.2815") < -z(arb(".1")) < arb("1.2816"), "z(0.1)")
    require(arb(".8416") < -z(arb(".2")) < arb(".8417"), "z(0.2)")
    require(phi(arb("1.2815")) < arb(".17551"), "density at 1.2815")
    require(phi(arb(".8417")) > arb(".27994"), "density at 0.8417")
    require(SQRT2PI > arb("2.5") and kappa(arb(".1")) < c, "kappa")
    require(z(arb(".4")) < -arb(1)/4, "z(0.4)")
    require(arb(8).sqrt() * (-arb(7)/16).exp() < 2, "density ratio")
    require(1 - 6*F(1, 10) - 2*F(1, 10)**2 == F(".38"), "L")
    require(c*(1 + SQRT2) < 2*low, "x1 <= 1/2")
    require(c*(1 + 3*SQRT2) < 4*low and 1 + 3*SQRT2*c*c < 4*low, "x1 > 1/2")
    print("Nonpositive correlations: PASS")


def mixed_sign():
    for p, m in zip(".0125 .025 .0375 .05 .075 .1 .15 .2".split(),
                    "2.24140 1.95996 1.78046 1.64485 1.43953 1.28155 1.03643 .84162".split()):
        require(abs(z(arb(p)) + arb(m)) < arb(".00001"), p)
    # Table in Section 6, followed by the claimed upper bound for the sum of probabilities.
    for row in [".05 .20 .202 .79 1.403 1.014 .208",
                ".10 .15 .221 .71 1.337 .915 .289",
                ".20 .05 .247 .60 1.089 .661 .395"]:
        q, d, c, low, t3, t4, cap = map(arb, row.split())
        a = q/4
        terms = [z(i*a) - d*z(a) for i in (3, 4)]
        prob = sum((1 + (x/SQRT2).erf())/2 for x in terms)
        require(all(x < 0 for x in terms) and prob < cap < 1-low, row)
        require(kappa(a) < c, row)
        m = 1 + 2*d
        b = 4*c*d / (1-d*d).sqrt()
        lhs3 = c*(2 + (4*m/(3*(1-m/2))).sqrt()) + 3*b
        lhs4 = arb(1)/3 + c*(2*(m-arb(".8"))/(arb("1.8")-m)).sqrt() + 2*b
        require(lhs3 < t3 < 2*low and lhs4 < t4 < 4*low/3, row)
        print("Mixed signs, q <=", row.split()[0], "PASS", lhs3.str(10), lhs4.str(10))


def tied():
    h = arb(1)/7
    d1 = (2*phi(z(h)) - phi(z(2*h))) / h
    d2 = (3*phi(z(2*h))/2 - phi(z(3*h))) / h
    require(d1/SQRT2PI < arb(".312") and d2/SQRT2PI < arb(".328"), "tied shifts")
    require(d1+d2 < arb("1.61") and -z(2*h) > arb(".56") and z(4*h) < arb(".19"), "tied cuts")
    c1, c2, e = F(".156"), F(2, 3)*F(".328"), F(3, 7)
    require(c1*F(4, 5) < e/3-F(1, 60) and c2*F(9, 10) < e/2-F(1, 60), "one small shift")
    for t in (F(4, 5), F(10, 9)):
        require(c1*t+c2/t < e-F(1, 60), "two shifts")
    require(F(25, 6)-F(5, 12)*F(".405") == 4-F(1, 480), "margin")
    require((arb(".83")/SQRT2).erf() < arb(".595"), "cut probability")
    require(arb("1.7")*(1-(arb("1.61")/arb("1.66")).cos()) < arb(".75"), "angle")
    require(arb("1.7")+z(2*(arb("1.7")/SQRT2).erfc()) > arb(".77"), "bounded tail")
    C = (2*arb(2).log()+3*arb("1.5").log())/arb(4).log()
    require(C < arb("1.88") and arb("1.55")-arb(".42625")/arb("1.7")**2 > arb(4).log(),
            "unbounded tail")
    require(F("1.88")**2*F("1.55") < 2*F("1.66")**2, "tail comparison")
    print("Tied pair: PASS", d1.str(10), d2.str(10))


def endpoints():
    # Exact rational bounds for the radicals in Section 3.2.
    a, b, c, d, e = map(F, "1.4142 1.4143 1.7321 2.4495 3.3166".split())
    require(a*a < 2 < b*b and 3 < c*c and 6 < d*d and e*e < 11, "radicals")
    u = 4 - 2*a - 8/c + 25*d/18
    v = 4 + 2*b - 8/c - 2*e/3
    require(u < F("-.0449") and v < F("-.0011"), "U endpoints")
    print("Upper bounds for U(log(3/2)) and U(log(11/4)):", u, v)


if __name__ == "__main__":
    nonpositive()
    mixed_sign()
    tied()
    endpoints()
    print("PASS")

"""Scalar checks for the quantitative five-test plateau lemma.
The spherical and rank arguments are in five-gap.md.
"""
from fractions import Fraction as F
from flint import arb, ctx


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    ctx.prec = 160
    t = (arb(1)/3).erfinv()*arb(2).sqrt()
    assert arb(430)/1000 < t < arb(431)/1000
    assert (2*t/arb(2).sqrt()).erfc()/2 > arb(1)/6
    assert 1/(2*arb.pi()).sqrt() < arb(2)/5
    sphere = arb(1)/6-2/(5*arb.pi())
    assert sphere > arb(1)/26
    for u in [1, 10]:
        density = u**4*(-arb(431*u)**2/(2*10**6)).exp()
        assert density > arb(9)/10
        print("Endpoint radial factor", u, density.str(14))
    delta = F(5, 6)-F(5, 7)
    b = F(43, 100)
    assert b > 2*delta
    slope = F(9, 10)*(b**4-(b-2*delta)**4)/(8*26*5*delta)
    assert slope > F(1, 5000)
    print("Direction mass bound", sphere.str(14), "threshold", t.str(14))
    print("PASS linear gap coefficient at least", slope, "above 1/5000")


if __name__ == "__main__":
    main()

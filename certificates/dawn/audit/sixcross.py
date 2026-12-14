"""Verify the six-test interaction table and enclose its constants."""
from itertools import product
from fractions import Fraction as F
from flint import arb
from sixnoise import score, median


def cells():
    n = 0
    gate = lambda x: 7 if x <= 2 else 4
    for r,k,i,j in product(range(1,7),range(1,7),(0,1),(0,1)):
        x,y = r+1-i, r+1-j
        for a in ((4,7) if r == 2 else (gate(x),)):
            d = int(a == 7)
            base = score(x,x,k,k,gate(x),gate(k))
            actual = score(x,y,k,k,a,gate(k))
            diff = actual-base
            if r == 2:
                if k <= 2:
                    assert diff == F(d-i,5)
                elif k <= 5:
                    assert diff == F(2*(d-i),15)
                else:
                    assert diff == d*i*j-i-F(2*(d-i),3)
                if d and k >= 3:
                    for new in (5,6):
                        delta = score(x,y,k,k,new,4)-actual
                        assert delta == (-F(2,15) if k <= 5 else F(2,3)-i*j)
            elif r == 5 and k <= 2:
                assert diff == F(i*(1-j),5)
            elif r == 6 and k > 2:
                assert diff == -i*(1-j)*(F(1,6) if k <= 4 else F(2,3))
            else:
                assert diff == 0
            n += 1
    print("PASS boundary rows", n)


def constants():
    # Expand the enclosures from night/audit/constant.txt outward.
    p = arb("1.49420739135821885589564483232146271 +/- 2e-35")
    deriv = arb("0.362228472351595063333037173414667572 +/- 2e-36")
    m = median()
    phi = lambda x: (1+(x/arb(2).sqrt()).erf())/2
    u = 1/arb.pi().sqrt()
    mad = u*(1+4*(-m*m/4).exp()*phi(m/arb(6).sqrt())
             -2*phi(m*(arb(2)/3).sqrt()))
    c = u+mad/3
    r2,r4,r5 = [(p*(arb(i)/6).log()).exp() for i in (2,4,5)]
    assert 2*(r5-r2)/15-(1-r5)/6 > arb("0.03")
    h2 = (u+mad)/2
    c2 = r2*(h2-m/5)+(r5-r2)*(h2-2*m/15)+(1-r5)*m/6
    c4 = u/2
    c5 = r2*u/5
    c6 = -u*((r4-r2)/6+2*(1-r4)/3)
    k = 12*(r2*c2+r4*c4+r5*c5+c6)
    for name,x in [("C2",c2),("C4",c4),("C5",c5),("C6",c6),
                   ("K",k),("loss correction",k*p/(6*deriv)),
                   ("threshold correction",k*p/(3*deriv*c))]:
        assert x.rad() < arb("1e-30")
        print(name,x)
    assert k > 0


if __name__ == "__main__":
    assert __debug__
    cells()
    constants()
    print("PASS")

"""Arb enclosures for the constants in optimal.md, equation (7)."""
from flint import arb, ctx
from fractions import Fraction as Q

ctx.prec = 256
def real(r):
    return arb(r.numerator) / r.denominator

rows = [(1,1,Q(2,3)),(Q(1,3),1,Q(-1,3)),(Q(2,3),1,-1),
        (Q(1,3),Q(1,3),Q(1,15)),(Q(1,3),Q(5,6),Q(-2,5))]
def values(p):
    J = D = M = arb(0)
    for s,t,w in rows:
        a,b = real(s).log(),real(t).log()
        v = real(w)*((a+b)*p).exp()
        J += v
        D += v*(a+b)
        M += v*(a-b)*(a-b)
    return J,D,M

def main():
    assert __debug__
    lo,hi = Q(1),Q(2)
    assert values(real(lo))[0] < 0 < values(real(hi))[0]
    for i in range(176):
        m = (lo+hi)/2
        val = values(real(m))[0]
        if val > 0:
            hi = m
        else:
            assert val < 0
            lo = m
    assert values(real(lo))[0] < 0 < values(real(hi))[0]
    p = real(lo).union(real(hi))
    J,D,M = values(p)
    assert J.contains(0) and D > 0 and M < 0
    y = p - p*(p-1)*M/(2*(2*p-1)*D)
    lam = D*(-y).exp()/(2*arb.pi()*p*(2*p-1).sqrt())
    constant = lam*((2*arb.pi()).log()*p+arb(2).log()*(p-2)).exp()
    for name,v in [('p*',p),('rho*',1/p-1),('D',D),('M',M),('y*',y),('lambda',lam),
                   ('exponent',2*p),('log power',p-2),('coefficient',constant)]:
        assert v.rad() < arb(10)**-48
        print(name,v.str(36))
    print('PASS 176 dyadic bisections, endpoints separated, radii below 1e-48')
if __name__ == '__main__':
    main()


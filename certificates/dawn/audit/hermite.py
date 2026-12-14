"""Six-null lower bound via Hermite projections and the bin counts for NO rejection."""
from math import comb
from fractions import Fraction
from flint import arb,arb_series,ctx
assert __debug__

def checked(q,r,n=6,m=160):
    assert 0<q<1 and -Fraction(1,n-1)<r<=0
    ctx.prec=384
    ctx.cap=2*m+1
    q=arb(q.numerator)/q.denominator
    r=arb(r.numerator)/r.denominator
    ratio=r/(1-r)
    delta=-n*ratio
    assert 0<=delta<1
    t=arb_series([0,1])
    prev=arb_series([0])
    weight=[arb_series([1])]
    for j in range(1,n+2):
        if j<=n:
            u=(2*j*q/n-1).erfinv()/(1-r).sqrt()
            upper=(1+(u-t/arb(2).sqrt()).erf())/2
        else:
            upper=arb_series([1])
        mass=upper-prev
        prev=upper
        powers=[arb_series([1])]
        for _ in range(j-1):
            powers.append(powers[-1]*mass)
        # The first j bins contain at most j-1 observations.
        weight=[sum(comb(n-i,k-i)*p*powers[k-i] for i,p in enumerate(weight) if i<=k) for k in range(j)]
    poly=weight[n]
    assert poly.prec>=2*m+1
    partial=poly[0]
    factor=arb(1)
    for k in range(1,m+1):
        factor*=ratio*(2*k-1)
        partial+=factor*poly[2*k]
    err=delta**(m+1)/(1-delta**2).sqrt()
    assert partial.rad()<arb('1e-23')
    return 1-partial+arb(0,err.upper())

if __name__=='__main__':
    a=checked(Fraction(1,20),Fraction(0))
    assert a.contains(arb(1)/20) or a.overlaps(arb(1)/20)
    print("independence",a.str(23))
    f=checked(Fraction(1,20),Fraction(-68207,500000))
    assert arb('0.05014534687120033159') < f < arb('0.05014534687120033161')
    print("equicorrelation -0.136414",f.str(23))
    print("PASS")


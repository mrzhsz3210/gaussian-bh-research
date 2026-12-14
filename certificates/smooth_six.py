"""A positive definite, smooth variant of the six-test lower witness.

Use with rectangles.py and smooth.md. Every number entering a strict
comparison here is rational or a real ball.
"""
from flint import arb, ctx


def cdf(x):
    return (-x/arb(2).sqrt()).erfc()/2


def check(bits):
    ctx.prec = bits
    eps = arb(4)/10**6
    tau = arb(1)/10**8
    h = arb(1)/120
    c = (arb(29)/30).erfinv()*arb(2).sqrt()
    assert 2 < c-tau < c+tau < 3
    assert cdf(c).contains(arb(59)/60) or cdf(c).overlaps(arb(59)/60)
    tail = cdf(arb(-6))
    weights = [arb(j)/240 for j in (7, 6, 227)]
    assert sum(weights).contains(1)
    a, b, d = weights
    # Below c-tau, the middle term is at most Phi(-2).
    low_min = a*(1-tail)
    low_max = a+b*cdf(arb(-2))+d*tail
    high_min = a*(1-tail)+b*cdf(arb(2))
    assert 3*h < low_min < low_max < 4*h
    assert 6*h < high_min
    # Plackett, angle form at equal cuts. The last two anchors use
    # c = -Phi^(-1)(2h), so their density bounds use the k=2 entry.
    squares = [((arb(k)/60-1).erfinv())**2 for k in range(1, 7)]
    assert (c*c/2).overlaps(squares[1])
    factors = [(-s).exp() for s in squares]
    loss = eps.asin()/arb.pi()*(4*sum(factors)+2*factors[1])
    omission = 4*tail+4*tau
    assert loss < arb(52314)/10**10
    assert omission < arb(44)/10**9
    lower = arb(5000674928594084519411997)/10**26
    assert lower > arb(1)/20
    assert lower - loss - omission > arb(5000147)/10**8
    print("bits", bits, "minimum eigenvalue", (eps*eps).str(9))
    print("lower signal bin bounds", low_min.str(11), low_max.str(11))
    print("upper signal bin lower bound", high_min.str(11))
    print("threshold loss cap", loss.str(13), "smooth exception cap", omission.str(13))
    print("retained lower bound", (lower-loss-omission).str(18))
    print("PASS smooth full-rank FDR above 0.05000147 using the certified original lower bound")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    for precision in (128, 256):
        check(precision)

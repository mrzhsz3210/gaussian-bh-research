"""Finite-level optima within the paired construction in pairmax.md."""
from flint import arb, ctx
from pairmax import cells

ctx.prec = 192


def check(d, target_rho, target_value, coeff):
    h = arb(1) / (4*d)
    z = [0] + [(1-2*i*h).erfinv()*arb(2).sqrt() for i in range(1,5)]
    w = z[4]
    if d == 2:
        assert w == 0 and z[1] < arb("1.16") and z[3] > arb("0.31")
    data = [((z[i]+z[j])**2/4-w*w, (z[i]-z[j])*(z[i]-z[j])/4, c)
            for i,j,c in coeff]
    D = lambda p: sum(c*(-p*(a+b/(2*p-1))).exp() for a,b,c in data)
    lo, hi = arb(1), arb(32)
    assert D(lo) < 0 < D(hi)
    for _ in range(124):
        p = (lo+hi)/2
        if D(p) < 0:
            lo = p
        else:
            assert D(p) > 0
            hi = p
    rho = 1/lo.union(hi)-1
    assert -1 < rho < 0

    proj = [i*h for i in range(5)]
    phi = [0] + [(-x*x/2).exp()/(2*arb.pi()).sqrt() for x in z[1:]]
    cur, prev = [1]*5, [0]*5
    value = arb(0)
    n = 1024
    for k in range(n+1):
        value += rho**k*sum(c*proj[i]*proj[j] for i,j,c in coeff)
        f = arb(k+1).sqrt()
        proj = [a*b/f for a,b in zip(phi,cur)]
        prev, cur = cur, [(x*y-arb(k).sqrt()*b)/f for x,y,b in zip(z,cur,prev)]
    tail = sum(abs(c) for i,j,c in coeff)*abs(rho)**(n+1)
    total = 10*h/3 + (value-tail).union(value+tail)/6
    err = arb("5e-19")
    assert abs(rho-arb(target_rho)) < err
    assert abs(total-arb(target_value)) < err
    print("q = 1/"+str(d), "rho", rho, "FDR", total)


if __name__ == "__main__":
    assert __debug__
    coeff = cells()
    check(100, "-0.457307677657683705", "0.008333345182445368", coeff)
    check(20, "-0.501491941158057554", "0.041669444647827582", coeff)
    check(10, "-0.539056935465416457", "0.083364639824187158", coeff)
    check(4, "-0.643263716213499626", "0.209244864253095537", coeff)
    check(2, "-0.912447181453200833", "0.435855805610077301", coeff)
    print("PASS")

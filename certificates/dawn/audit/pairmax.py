"""Integer box comparison and independent Arb bounds for pairmax.md."""
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx

ctx.prec = 144


def score(i, j, a, b):
    r = max(k for k in range(5) if sum(x <= k for x in (i, j, a, b)) >= k)
    return F(6 * ((i <= r) + (j <= r)), max(1, r))


def cells():
    base = (0, 6, 2, 2, 0, 0)
    gate = lambda i: 5 if i == 1 else 3
    w = [[score(i,j,gate(i),gate(j)) - base[i] - base[j]
          for j in range(1,6)] for i in range(1,6)]
    assert all(w[i][4] == 0 and w[4][i] == 0 for i in range(5))
    print("W*", [[int(x) for x in row] for row in w])
    for i,j,a,b in product(range(1,6),repeat=4):
        if (a <= 3) == (i > 1) and (b <= 3) == (j > 1):
            assert score(i,j,a,b) <= score(i,j,gate(i),gate(j))
    coeff = {(i+1,j+1):(1 + (i < j)) *
             (w[i][j]-w[i+1][j]-w[i][j+1]+w[i+1][j+1])
             for i in range(4) for j in range(i,4)}
    assert {k:v for k,v in coeff.items() if v} == {
        (1,1):1, (1,3):-4, (1,4):-2, (3,4):-4, (4,4):3}
    return [(i,j,int(c)) for (i,j),c in coeff.items() if c]


def asymptotics(coeff):
    data = []
    for i,j,c in coeff:
        x,y = (arb(4)/i).log(),(arb(4)/j).log()
        data.append((x+y,arb(0) if i==j else (x-y)**2/4,c))
    lo,hi = arb(1),arb(2)
    for _ in range(96):
        p = (lo+hi)/2
        val = sum(c*(-p*x).exp() for x,_,c in data)
        if val < 0:
            lo = p
        else:
            assert val > 0
            hi = p
    p = lo.union(hi)
    deriv = -sum(c*x*(-p*x).exp() for x,_,c in data)
    first = sum(c*(-p*x).exp()*(p*x+(p-p/(2*p-1))*y) for x,y,c in data)
    amp = deriv*(first/deriv).exp()/(12*arb.pi()*p*(2*p-1).sqrt())
    for name,x,target in [
        ("p",p,"1.603371064771"),
        ("rho",1/p-1,"-0.376314053576"),
        ("second coefficient",-first/deriv,"1.747641037508"),
        ("amplitude",amp,"0.002813858473")]:
        print(name,x)
        assert abs(x-arb(target)) < arb("0.0000000000005")


if __name__ == "__main__":
    assert __debug__
    asymptotics(cells())
    print("PASS")

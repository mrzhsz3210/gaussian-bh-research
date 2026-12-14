"""One-sided slope bounds for the six-test families with four or five true nulls."""
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx

assert __debug__
ctx.prec = 128
den = 100000
qlo,qhi = F(4990,den),F(5010,den)

def radius(k,q):
    return (1-arb(k*q.numerator)/(3*q.denominator)).erfinv()*arb(2).sqrt()

def ceiling(p):
    i = int((p*den).mid().ceil().unique_fmpz())
    assert 0 <= i <= den and p*den < i
    return F(i,den)

def prob(k,r,positive):
    if not positive:
        return r*qhi/6
    delta = radius(r,qhi)**2-radius(k,qlo)**2
    assert delta > 0
    return ceiling((delta/2).sqrt().erfc()/2)

def envelope(n,m,d,positive):
    steps = []
    for k,s,a,g in product(range(2,7),range(1,n),range(m+1),range(1,m+1)):
        if not (a <= g <= d and s+1+g <= k <= n+g and k > d):
            continue
        r = s+a
        weight = (g-F(k*a,r))/s
        if weight > 0:
            steps.append((prob(k,r,positive),weight))
    knots = sorted({F(0)} | {p for p,w in steps})
    return sum((v-u)*max(w for p,w in steps if p>=v)
               for u,v in zip(knots,knots[1:]))

for n in (4,5):
    m = 6-n
    pos = sum(envelope(n,m,d,True) for d in range(1,m+1))
    neg = sum(envelope(n,m,d,False) for d in range(1,m+1))
    print(n,'true, per peer',pos,neg)
    for N in range(n):
        up = F(n,6)*((1+m)*(1+F(n-1-N,2))+7*N*qhi)
        down = F(n,6)*((n-1-N)*pos+N*(neg+m*qhi))
        assert up <= 5 and down <= (F(17,25) if n==4 else F(9,20))
        print('negative peers',N,'up',up,'down',down)

def peer_upper(t):
    angle = arb(t)/64
    arg = radius(6,qhi)*angle.sin_pi()/angle.cos_pi()
    return (arg/arb(2).sqrt()).erfc()/2

for t,w in ((2,436),(3,404),(4,373)):
    assert 1000*peer_upper(t) < w and 7*qhi < 3*F(w,1000)
up_refined = 2+F(500+2*436+2*404+373,1000)
assert up_refined < F(114,25)
gap = F(5014534,10**8)-F(180509,3600000)
left = gap-(F(21,20)+F(17,25))*F(228,10**8)
right = gap-(F(114,25)-F(3,4))*F(103,10**8)
assert left > 0 and right > 0
print('PASS four-true extension margins',left,right)
gap5 = F(5014534,10**8)-F(28853,576000)
left = gap5-(F(21,20)+F(9,20))*F(35,10**6)
right = gap5-(5-F(3,4))*F(125,10**7)
assert left > 0 and right > 0
print('PASS five-true extension margins',left,right)


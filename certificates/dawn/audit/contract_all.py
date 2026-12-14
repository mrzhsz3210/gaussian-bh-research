"""Uniform contraction for z >= Phi^{-1}(0.975). See contract_all.md."""
from flint import arb as R, ctx

assert __debug__
ctx.prec = 128
sqrt2 = R(2).sqrt()
norm = 1 / (2*R.pi()).sqrt()

def phi(x):
    return norm * (-x*x/2).exp()

def tail(x):
    return (x/sqrt2).erfc()/2

# All numerical evaluation is at the largest nominal level.
z = {j: sqrt2 * (1-R(j)/80).erfinv() for j in range(1,5)}
delta = (R(3)/1000).sqrt()
s = (1-delta**2/4).sqrt()
a = 5/(8*s)
assert z[4] > 2*delta and a < 1
assert 2*(1-delta**2/2)**2-1 > R(5)/8

for c in (2,3,4):
    loss = R(0)
    for j in (1,2,3):
        ratio = phi(z[j])/phi(z[c]) if j <= c else R(j)/c
        v = (z[j]-z[j+1])/delta
        b = z[j]*delta/2
        loss += ratio/s * (b*b/2).exp() * (phi(v-b)-(v-b)*tail(v-b))
    gain = R(0)
    used = 0
    for i in range(200):
        u, w = R(i)/100, R(i+1)/100
        x = (z[c]+delta*w/2)/s
        safe = R(1)
        if c < 4:
            t = (z[4]-a*x)/(1-a*a).sqrt()
            if not (t > w and z[4] > w):
                continue
            safe -= (4-c)*(tail((t*t-w*w).sqrt())+tail(z[4]-w))
            if not safe > 0:
                continue
        gain += (phi(u)-phi(w))*phi(x)/phi(z[c])*safe/(c-1)
        used += 1
    print(c, 'cells', used, 'gain', gain.str(14), 'twice loss', (2*loss).str(14))
    assert gain > 2*loss + R(1)/1000

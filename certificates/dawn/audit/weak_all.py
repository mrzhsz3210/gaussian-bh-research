"""Two endpoint comparisons suffice for all 0 < q <= 1/20 and |rho| <= 1/10."""
from flint import arb as A, ctx

assert __debug__
ctx.prec = 128
sqrt2 = A(2).sqrt()
norm = 1 / (2*A.pi()).sqrt()

def phi(x):
    return norm * (-x*x/2).exp()

def tail(x):
    return (x/sqrt2).erfc()/2

def levels(q):
    return {j: sqrt2*(j*q/4).erfcinv() for j in (2,3,4)}

R = A(1)/10
z = levels(A(1)/20)
cut = A(23)/10
zz = levels(2*tail(cut))
a = A(15)/4
p0 = 160*tail(a)
M = (a+z[2])*R/(1-R)
assert z[4] < cut and M < z[4] and 0 < p0 < 1
prob = 1 - 2*(tail(z[4]-M)+tail(z[4]+M))
gain = (4*prob/(1+R) * (-R**2*(a-z[2])**2/(2*(1-R**2))).exp()
        * (A(2).log()-p0/2))
print('gain', gain.str(14))
assert gain > A(196)/100

C = 1-R-4*R**2/(1-R)
assert C > 0 and R*cut**2 < (1-R)**2
factor = 8*phi(A(1))*R / ((1-R**2).sqrt()*(1-R)**2*C)
for endpoint, low, bounded in [(z[4],z,True),(cut,zz,False)]:
    loss = A(0)
    for j in (2,3,4):
        ratio = zz[j]/zz[2] if bounded else A(1)
        loss += j*A(j).log()*ratio**2*phi(low[j])/(low[j]*tail(low[j]))
    loss *= factor*(-R*endpoint**2/(1-R)).exp()
    print('region beginning at', endpoint.str(8), 'loss', loss.str(14))
    assert loss < A(192)/100

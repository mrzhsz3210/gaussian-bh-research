"""Certified one-dimensional integrals for the spectral-floor expansion."""
from flint import arb, acb, ctx

ctx.prec = 128
pi = arb.pi()
sqrt2 = arb(2).sqrt()
norm = 1/(2*pi).sqrt()
lo = arb(16821951952033)/10**13
hi = arb(16821951952034)/10**13

def phi(x):
    return norm*(-x*x/2).exp()

def cdf(x):
    return (-x/sqrt2).erfc()/2

def enclose(f):
    v = acb.integral(lambda z, analytic:f(z), -14, 14, rel_tol=arb('1e-22'), abs_tol=arb('1e-22'))
    assert v.is_finite() and v.imag.contains(0) and v.real.rad()<arb('1e-19')
    return v.real + arb(0,arb('1e-30'))

def K(b):
    return enclose(lambda x: phi(x-b)*cdf(x)**3)

assert __debug__ and 0<lo<hi<2 and 24*phi(arb(12))/12<arb('1e-30')
p,r = K(lo), K(hi)
assert p < arb(3)/4 < r
print('PASS beta in (1.6821951952033, 1.6821951952034)',p.str(20),r.str(20))
integral = enclose(lambda x:6*phi(x)*cdf(x)*(phi(x)*cdf(x-lo)+phi(x-lo)*cdf(x)))
A = integral + lo*(p-arb(3)/4) + arb(0,(hi-lo).upper())
B = 3/(2*pi.sqrt())
assert arb('0.6103104422276') < A < arb('0.6103104422280')
print('PASS A',A.str(16),'B',B.str(16))
for q in [arb(1)/20,arb(1)/10]:
    h=q/4
    a=lambda j:-(2*j*h).erfcinv()*sqrt2
    C=(A*phi(a(3))+3*B*phi(a(4))/4)/phi(a(1))
    print('q',q.str(5),'coefficient for deficit/h',C.str(15))
print('q to zero', (3*A+3*B).str(15))

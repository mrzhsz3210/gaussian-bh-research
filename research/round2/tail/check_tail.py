"""Arb enclosures for the scalar inequalities in proof.md. No binary floats."""
from flint import arb as A, ctx

ctx.prec = 120


def check(name, value, limit):
    if not value < A(limit):
        raise ArithmeticError(name, value, limit)
    print(name, value.str(12), "<", limit)


def phi(x):
    return (-x*x/2).exp() / (2*A.pi()).sqrt()


z = A(120)
r = A(71)/72
R = A("0.9998")
q0 = 2*(z/A(2).sqrt()).erfc()
print("q0", q0.str(12))
check("1 scale", R**2 + 2*A(4).log()/z**2, "1")
check("2 discarded pairs", 24*q0, "1e-8")
check("3 far", A(24).log()*phi(A(0))/(R*(1-81/(4*z*z)).sqrt()), "1.28")
check("4 common weights", 2*phi(A(0))*sum(
    k*abs((A(k)/3).log()) for k in range(1, 5))/(R*r), "2.5")
check("5 mean", phi(A(0))*(1+A(3).log())/(R*r), "0.9")
check("5 scale", 4*phi(A(1)), "1")
check("5 variance", 1/(4*r*r), "0.26")

area = sum(3*(A(3*(j+1))/(4*j)).log()/4 - (A(4)/(j+1)).log()/4
           for j in (1, 2))
check("8 area", area, "0.148")
for v, eps in ((1, "0.024"), (3, "0.063")):
    check("8 wide", A(1)/4 + A("0.4")*A("0.148")/v + A(eps), A(1)/3)
for x, limit in (("1.4", "0.108"), ("1.35", "0.12")):
    check("8 Mills", phi(A(x))/A(x), limit)
check("8 cut 1", A("0.4").exp(), A(3)/2)
check("8 cut 2", A("0.35").exp(), A(10)/7)
check("8 width", 2*(A(7)/6).log(), "0.31")
b = A(3)/4
L1 = A(17)/6 - 2*A(2).sqrt()
Lb = b.sqrt()*(L1 + 2*(1-b.sqrt())/3 - (1/b.sqrt()-1)/2)
def bonus(x):
    return 2*((1+x/3).sqrt()-1)**2

check("9 short", A("0.18").exp(), A(4)/3)
check("9 middle", 4-2*A(2).sqrt()-8/A(3).sqrt()+4*A(2).sqrt()/3
      + 13/(6*A(2).sqrt()), "-0.029")
check("9 left", Lb+bonus(b)-L1-bonus(A(1)), "-0.01")
check("9 right", -b.sqrt()*A("0.0075")/(A("1.3")**3).sqrt(), "-0.0043")
for v in (A("0.2"), A(1)):
    check("9 kernel", -A("-0.09").exp()*phi(1+A("0.18")/v)/v, "-0.18")


def error(v):
    return (A("3.4")*v+A("0.26")*v*v)/z**2


for n, (d, term, limit) in enumerate((
        (4, A(0), "0.961"),
        (7, A(1)/2 + error(4), "0.886"),
        (9, A(5)/6 + error(4) + error(11), "0.983"))):
    cross = 4*n*(3-n)*(-R**2*d*d/8).exp()
    check(f"6 n={n}", term + (3-n)*A("1.28")/d + cross + A("1e-8"), limit)

small = error(A("0.2"))
check("6 narrow", A(3)/4*(1+3*A("0.4")*A("0.2")) + 3*small, "0.931")
for k in (1, 2, 3):
    check(f"6 middle k={k}", 1-A("0.00045")*k+k*error(1)+(3-k)*small, "0.99992")
check("6 wide", 1-A("0.024")/2+3*error(3), "0.991")
check("6 widest", 1-A("0.063")/2+sum(error(v) for v in (4, 11, 20)), "0.987")
print("PASS")

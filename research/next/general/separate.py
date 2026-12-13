"""Exact finite checks for the common interval 0 < q <= 1/2500."""
from fractions import Fraction as F

q=F(1,2500)

def factor(r,n,m):
    return F(n,n+m)*(1+sum(F(r,n+j*r) for j in range(1,m+1)))

def upper(K,c,w):
    j=0
    while c**j<K:j+=1
    return c/(1-w/2)*(1+q*c*(j+1)/w)

def test(a,b):
    if not a>b:
        raise ArithmeticError((a,b))
    print('PASS',a.numerator*1000000//a.denominator,'>',-(-b.numerator*1000000//b.denominator),'in millionths')

def block(K,n,m):
    r,d=divmod(K,n+m)
    return F(d,K)+F(K-d,K)*factor(r,n,m)*(1-(r+d-1)*q)

u=lambda K:upper(K,F(11,10),F(1,5))
test(min(max(block(k,n,m) for n,m in [(4,2),(5,2),(5,3),(6,2)]) for k in range(51,101)),u(100))
test(min(block(k,5,2) for k in range(101,1001)),u(1000))
test(F(975,1001)*factor(37,20,7)*(1-395*q),u(10000))
test(F(919,1000)*factor(30,20,7)*(1-29*q),upper(10**14,F(7,6),F(1,3)))
r=100000
m=400
bad=(m+2)*q+(3*q)**2/(1-3*q)
test((1-F(r*(r+m),10**14))*factor(r,r,m)*(1-bad),F(544,100))
# e < 2.72 via sum to 6 and a geometric upper bound for the rest.
from math import factorial
test(F(272,100),sum(F(1,factorial(i)) for i in range(7))+F(8,7*factorial(7)))


"""Constants in the level extension, using the independently certified null bound."""
from fractions import Fraction as F
from math import comb
from flint import arb, ctx

assert __debug__
ctx.prec = 128
q = F(1,20)
lo, hi = F(49974,10**6), F(50007,10**6)
mixed = F(28853,576000)
null = F('0.05014534687120033159')
r = arb(68207)/500000

def tail(x):
    return (x/arb(2).sqrt()).erfc()/2

assert tail(2)*60 > 1 and tail(arb(3)/2)*20 > 1
assert (-4*r/(1-r)).exp()/(1-r*r).sqrt() < arb(11)/20
assert (-9*r/4).exp() < arb(3)/4

def density(k):
    return F(11,20) if k == 2 else F(3,4)**comb(k,2)

loss = sum(k*comb(5,k-1)*((k*q-F(499,10000))/6)**(k-1)*density(k) for k in range(1,7))
assert loss < F(21,20)
left = null-mixed-(1+F(21,20))*(q-lo)
right = null-mixed-(F(25,3)-F(3,4))*(hi-q)
assert min(left,right) > 0
print('PASS levels',lo,hi,'margins',left,right)

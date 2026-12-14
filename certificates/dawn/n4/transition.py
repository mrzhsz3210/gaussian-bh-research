"""Check the elementary normal-quantile inequalities and locate the transition."""
from flint import arb,ctx
assert __debug__
ctx.prec=160
def z(t):
    return (1-2*t).erfinv()*arb(2).sqrt()
def condition(q):
    return z(2*q/3)+3*z(q)
assert z(arb(1)/6)<1
assert arb(1)/3<z(arb(1)/3)<arb(9)/20
assert z(arb(1)/5)>arb(4)/5
assert z(arb(3)/5)>-arb(3)/10
assert (arb(3)/2).log()>arb(2)/5
a=arb('0.5461179606581724860899406546')
b=a+arb(1)/10**28
assert condition(a)>0 and condition(b)<0
print('PASS transition in (0.5461179606581724860899406546, 0.5461179606581724860899406547)')
print('endpoint values',condition(a),condition(b))

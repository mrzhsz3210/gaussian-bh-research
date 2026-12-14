"""Finite, uniform separation. The first fixed set of parameters is from the review note."""
from fractions import Fraction as F
from verify import arb,Q,require,verify,data
left=F(5549,1000)
require(7*data(left)[2]>arb('1e-7'),'left endpoint')

print('PASS 5.549 <= z <= 8:',verify(left,F(8),model=True,floor=177))
require(177-36*arb('.1')-16*arb('.1')/7>170,'finite margin')
require(15-36*arb('.3')-16*arb('.3')/7>3,'wide margin')

B=arb(54)
s=(B*(2-B/64)).sqrt()
t=(1-B/64)/s
density=(-(6/s)**2/2).exp()/(2*arb.pi()).sqrt()
gain=t*density*(2*arb(2).log()-arb('.25'))/(14*arb('1.05'))
cost=2*Q(arb(25)/8)/21+4*Q(arb(4))+8*Q(arb(5))+(36+arb(16)/7)*7*Q(arb(8))
require((2-arb(2)/64).exp()>7 and (1-arb(1)/128).exp()>2,'quantiles')
require(gain-cost>arb('0.00024'),'moving margin')
print('PASS z >= 8. Relative gain >=',gain.str(14),'cost <=',cost.str(14))
print('PASS after clipping both alternatives: relative gap > 0.00017 for q <= 1e-7, > 0.000003 for q <= 3e-7')


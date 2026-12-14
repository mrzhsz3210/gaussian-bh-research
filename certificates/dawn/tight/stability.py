"""Small constants in the uniform quantitative stability proof."""
from fractions import Fraction as F
from flint import arb, ctx

ctx.prec = 128
phi0 = 1 / (2*arb.pi()).sqrt()
assert (22500000000000-22479186003241)*10000 > 34*6000000000000
assert 12*(arb(1)/512-(16*arb(28)/100)**2/2).exp() < arb(1)/1000
assert phi0*(-arb(1)/512).exp() > arb(397)/1000
assert (6-27*F(2,1000))/24 > F(24,100)
assert F(24,100)*F(397,1000)*3 > F(28,100)
assert F(24,100)*F(397,1000)*11 > 1
print('PASS spectral lower bound')
assert 4*(1+20*F(2,3)/F(24,100)) < 227
assert F(227,512) < F(444,1000)
assert 8*phi0 < arb(32)/10
assert 11+(F(52,10)+F(512,100)*F(444,1000))*227 < 1800
assert 46*phi0 < 19 and 3*arb(1).exp() < 19
print('PASS stability constants 1/1800 and 19')

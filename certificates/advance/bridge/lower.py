"""A lower bound on s_5(.05) from two replicated Gaussian blocks."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rank2'))
from verify import arb,joint,require
def x(i):return (arb(i)/50).erfcinv()*arb(2).sqrt()
def C(i,j):return joint(x(i),x(j),-arb(1)/5)
bound=arb(1)/20+C(5,5)-C(2,5)-C(5,3)
require(bound>arb('0.05010'),'two-block all null')
print('PASS s5(0.05) >=',bound.str(20),'> 0.05010')

"""Strict one-sided lower bound within the independent-residual class."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'shift'))
from two import integral,arb
assert __debug__
n=20
value=integral(n,arb(19)/4,-arb(31)/50)
print('K=21 critical one-sided', (value/21).str(16))
assert value>arb('21.04')
print('PASS')

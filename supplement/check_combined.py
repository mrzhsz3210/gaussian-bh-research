"""Exact comparisons for the integration corollary in smooth_seven.md.
No integration here. Read the endpoint certificates separately.
"""
from fractions import Fraction as F

def test():
    # Units 1e-6. These are the outward error balls printed in review/logs/checks.txt.
    if not (F('694.8') + F('.0907') < 695 and F('13.1') + F('.0347') + F('2.1') < 16):
        raise ArithmeticError("Endpoint budget")
    r = F(11,10)
    lower, upper = F('1.0025'), F('1.0413')
    if not (lower**35 < r and upper**1000 > r**423):
        raise ArithmeticError("Power comparison")
    # E(1)<695; B0(1)<16; 4*q0 in the same units is 0.4.
    gap = 725*lower - 679*upper - F('16.4')*r
    if gap <= 0:
        raise ArithmeticError("Margin")
    print("PASS endpoint decimals, exact powers and clipped gap at r=11/10")
    print("Lower comparison at this endpoint in units 1e-6:", gap, "=", float(gap))
    print("Conditional on the archived enclosures and the analytic slope inequalities.")

if __name__ == '__main__':
    test()

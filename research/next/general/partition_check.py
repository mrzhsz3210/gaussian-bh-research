"""Exact comparisons for the first change of optimal partition at K=16.
All logs are natural. Verify by exponentiating positive integer multiples.
"""
from fractions import Fraction as F

def ratio(a):
    # exp(a*(F(a) - 4 log 2)) where F(a)=W(a,1)/a.
    return F((a+1)**((a+1)**2),a**(a*(a+1))*2**(4*a))

def check():
    for n in range(2,16):
        for a in range(2,n+1):
            if not ratio(a)**(n-a)<2**(2*a*(a-1)):
                raise ArithmeticError((n,a))
    if not ratio(3)**13>2**12:
        raise ArithmeticError("16")
    print("PASS K=2..15, 105 comparisons. K>=16: (3,1,...,1) beats all singletons.")

if __name__=="__main__":
    check()

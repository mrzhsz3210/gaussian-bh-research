"""Independent double-precision diagnostic for the 6-test comparison."""
from math import sqrt, exp, pi
from itertools import product
from scipy.integrate import quad
from scipy.special import ndtri, ndtr

def fdr(mixed):
    # Work in integer units of h=1/120. Code 120 stands for the last bin.
    rho = -0.5 if mixed else -0.2
    cuts = [0,1,2,3,4,5,6,120]
    z = [ndtri(x/120) for x in cuts]
    s = sqrt(1-rho**2)
    total = 0.
    for i,j in product(range(1,8), repeat=2):
        u,v = cuts[i],cuts[j]
        true = [u,u,v,v] if mixed else [u]*3+[v]*3
        alt = [120 if x<=2 else 4 for x in (u,v)] if mixed else []
        k = max((r for r,p in enumerate(sorted(true+alt),1) if p<=r), default=0)
        if k==0: continue
        weight = sum(p<=k for p in true)/k
        def integrand(x):
            dy = ndtr((z[j]-rho*x)/s)-ndtr((z[j-1]-rho*x)/s)
            return exp(-x*x/2)*dy/sqrt(2*pi)
        total += weight*quad(integrand,z[i-1],z[i],epsabs=1e-15,epsrel=1e-13)[0]
    return total

if __name__=='__main__':
    a,b=fdr(True),fdr(False)
    print('Mixed',a,'Feasible all-null',b)
    if not (.05<a<b and abs(a-.05000620047130850)<1e-13 and abs(b-.05011935404074490)<1e-13):
        raise ArithmeticError("Comparison failed")
    print('PASS numerical diagnostic only, no rigorous enclosure')

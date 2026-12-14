"""Uniform mixed-null bounds for one alternative and two finite HR slopes."""
from fractions import Fraction as F
from functools import lru_cache
from flint import arb, ctx

ctx.prec=90
N=64
L=9*N
rt=arb(2).sqrt()


def require(ok,what):
    if not ok:
        raise ArithmeticError(what)


def cdf(x):
    return (x/rt).erf()/2+arb(1)/2


@lru_cache(None)
def C(i,j,k):
    if k==0:
        return arb(min(i,j))
    if k==L+1:
        return arb(0)
    d=arb(k)/N
    z=(arb(j)/i).log()/d
    return i*cdf(z-d/2)+j*cdf(-z-d/2)


@lru_cache(None)
def g(a,k):
    if k==0:return arb(1)
    return 2*cdf((a+1)*(arb(a+1)/a).log()*N/(2*k))-1


def oracle(a,b,i,j):
    n=a+b
    if i<=a or j<=b or max(i,j)<=n:return F(1)
    if max(i,j)<=n+1:return F(n,n+1)
    if i<=a+1:return F(a,a+1)
    if j<=b+1:return F(b,b+1)
    return F(0)


def verify(a,b):
    n=a+b
    terms=[]
    for i in range(1,n+2):
        for j in range(1,n+2):
            w=oracle(a,b,i,j)-oracle(a,b,i+1,j)-oracle(a,b,i,j+1)+oracle(a,b,i+1,j+1)
            if w:
                terms.append((i,j,arb(w.numerator)/w.denominator))
    peak=arb(0)
    for k in range(L+1):
        # d in [k/N,(k+1)/N], or [L/N, infinity).
        val=arb(a)/(a+1)+arb(b)/(b+1)
        for i,j,w in terms:
            val+=w*C(i,j,k if w>0 else k+1)
        if val>arb("0.87"):
            f=1-C(a,n+1,k)/a
            h=1-C(b,n+1,k)/b
            best=arb(10)
            for l in range(k+1):
                # Lower distances to the two groups. Their sum is at least k/N.
                v=arb(a)/(a+1)*(f-g(a,l)).max(0)
                v+=arb(b)/(b+1)*(h-g(b,max(0,k-1-l))).max(0)
                best=best.min(v)
            val-=best
        require(val<arb("0.90"),(a,b,k,val))
        peak=peak.max(val)
    return peak


if __name__=="__main__":
    for n in range(2,7):
        for a in range(1,n//2+1):
            print(a,n-a,verify(a,n-a).str(12),flush=True)
    print("PASS, excess below 9/10")

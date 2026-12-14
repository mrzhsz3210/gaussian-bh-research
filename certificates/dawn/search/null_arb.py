"""Certified equicorrelated Gaussian Simes probabilities via an imaginary common factor."""
from flint import arb, acb, ctx
from math import comb
from fractions import Fraction as Q
assert __debug__

def certified(q, r, n=6, goal=16):
    assert 0<q<1 and -Q(1,n-1)<r<=0
    ctx.prec=128
    q=arb(q.numerator)/q.denominator
    r=arb(r.numerator)/r.denominator
    z=[None]+[(2*q*j/n-1).erfinv()*arb(2).sqrt() for j in range(1,n+1)]
    scale=(2*(1-r)).sqrt()
    factor=acb(0,(-r).sqrt())
    def integrand(u,analytic):
        v=factor*u
        F=[None]+[(1+((x-v)/scale).erf())/2 for x in z[1:]]
        A=[1]*(n+1)
        for i in range(n-1,-1,-1):
            A[i]=1-sum(comb(n-i,j-i)*F[j]**(j-i)*A[j] for j in range(i+1,n+1))
        return (1-A[0])*(-u*u/2).exp()
    c=(1+(n-1)*r)/(1-r)
    assert c>0
    L=1
    while True:
        tail=(L*(c/2).sqrt()).erfc()/c.sqrt()
        if tail<arb(10)**(-goal-3):break
        L+=1
    tol=arb(10)**(-goal-4)
    result=acb.integral(integrand,0,L,abs_tol=tol,rel_tol=tol).real*(2/arb.pi()).sqrt()
    assert result.rad()<arb(10)**(-goal-1)
    return result+arb(0,tail.upper())
if __name__=="__main__":
    for k,r,q in [(3,"-.167",".05"),(6,"-.1364",".05")]:
        v=certified(Q(q),Q(r),k)
        print(k,r,q,v,flush=True)
        if k==3:assert arb("0.05014035868444")<v<arb("0.05014035868445")
        if k==6:assert arb("0.05014534686")<v<arb("0.05014534688")
    print("PASS")


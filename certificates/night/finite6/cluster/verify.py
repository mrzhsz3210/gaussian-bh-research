"""Arb evaluation of the closed pairwise bound. No quadrature or optimizer."""
from flint import arb,ctx
from fractions import Fraction as F
from itertools import combinations_with_replacement
ctx.prec=112

def require(ok):
    if not ok:raise ArithmeticError('failed')

def real(x):return arb(x.numerator)/x.denominator

def discrete(K):
    cases=0
    for n in range(1,K):
        for b in combinations_with_replacement(range(1,K+2),n):
            B=sum(min(F(1),F(n,j)) for j in b if j<=K)/n
            A=sum(F(1,j) for j in b if j<n)
            upper=B+(1-B)*A
            for rank in range(1,K+1):
                j=sum(k<=rank for k in b)
                if j<=rank<=j+K-n:require(F(j,rank)<=upper)
            cases+=1
    print('PASS K',K,'ordered truth bin states',cases)

def check(K,q0,rho):
    q=real(q0)
    t=real(rho).acos()
    root2=arb(2).sqrt()
    z=[None]+[(2*j*q/K-1).erfinv()*root2 for j in range(1,K+1)]
    def crossing(i,j):
        x,y=z[i],z[j]
        d=y-x
        require(d>0)
        area=t*(-d*d/(2*t*t)).exp()-d*(arb.pi()/2).sqrt()*(d/(root2*t)).erfc()
        return (-(x+y)**2/8).exp()*area/(2*arb.pi()*q)
    C={(i,j):crossing(i,j) for i in range(1,K-1) for j in range(i+1,K+1)}
    scores=[]
    for n in range(1,K):
        cost=real(F(n,K)*(1+sum(F(1,j) for j in range(n+1,K+1))))
        for i in range(1,n):
            a=F(1,i) if i==n-1 else F(1,i*(i+1))
            for j in range(n,K+1):
                b=F(n,K) if j==K else F(n,j*(j+1))
                cost+=(n-1)*real(a*b)*C[i,j]
        scores.append(cost)
    return scores

def find(K,q,den=10000):
    low,high=0,den
    while low+1<high:
        b=(low+high)//2
        if all(x<1 for x in check(K,q,F(b,den))):high=b
        else:low=b
    require(high<den)
    scores=check(K,q,F(high,den))
    require(all(v<1 for v in scores))
    top=arb(0)
    for v in scores:top=top.max(v)
    print('PASS K',K,'q >=',q,'rho >=',F(high,den),'FDR/q <=',top.str(14))
    if K==6 and q==F(1,20):
        for n,v in enumerate(scores,1):print('   n',n,v.str(14))

if __name__=='__main__':
    discrete(6)
    for k in range(4,11):find(k,F(1,20))
    for q in (F(1,1000),F(1,100),F(1,10),F(1,5),F(1,2)):find(6,q)


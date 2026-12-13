"""A rigorous obstruction for a five-dimensional relaxation using only bin pairs."""
from functools import lru_cache
from itertools import combinations_with_replacement
from flint import arb,acb,ctx,arb_mat,fmpq_mat,fmpq

ctx.prec=110
cut=[arb(i)/100 for i in range(6)]+[arb(1)]
z=[0]+[arb(2).sqrt()*(2*p-1).erfinv() for p in cut[1:6]]


@lru_cache(None)
def C(i,j,alt=False):
    if i==0 or j==0:return arb(0)
    if i==6 or j==6:return cut[min(i,j)]
    x,y=z[i],z[j]
    rho=(arb(7)/10).sqrt() if alt else arb(3)/5
    def density(r,analytic):
        d=1-r*r
        return (-(x*x+y*y-2*r*x*y)/(2*d)).exp()/d.sqrt(analytic=analytic)
    return cut[i]*cut[j]+acb.integral(density,0,rho).real/(2*arb.pi())


def column(b,off):
    m=[b.count(i) for i in range(1,7)]
    lhs=[m[i]*(m[j]-(i==j)) for i,j in combinations_with_replacement(range(6),2)]
    lhs.extend(x*off for x in m)
    p=sorted([6 if off else 1,*b])
    r=max([0]+[i for i,x in enumerate(p,1) if x<=i])
    payoff=fmpq(sum(x<=r for x in b),max(1,r))
    return lhs,payoff


def verify():
    rhs=[]
    for i,j in combinations_with_replacement(range(1,7),2):
        rhs.append(12*(C(i,j)-C(i-1,j)-C(i,j-1)+C(i-1,j-1)))
    rhs.extend(4*(C(i,4,True)-C(i-1,4,True)) for i in range(1,7))
    states=[column(b,off) for off in [1,0] for b in combinations_with_replacement(range(1,7),4)]
    basis=[1,35,44,45,50,51,54,67,69,73,74,75,101,105,108,118,126,127,181,206,216,226,230,236,246,250,251]
    B=fmpq_mat([states[i][0] for i in basis])
    inv=B.inv()
    sol=arb_mat(inv.transpose())*arb_mat(27,1,rhs)
    for mass in sol.entries():
        if not mass>arb(7)/100000:raise ArithmeticError(mass)
    lower=min(sol.entries())
    price=inv*fmpq_mat(27,1,[states[i][1] for i in basis])
    for col,val in states:
        if (fmpq_mat([col])*price)[0,0]<val:raise ArithmeticError((col,val))
    obj=(arb_mat(price.transpose())*arb_mat(27,1,rhs))[0,0]
    if not arb('0.05171916')<obj<arb('0.05171918'):raise ArithmeticError(obj)
    print('PASS, exact dual and',len(states),'states')
    print('minimum basic probability',lower.str(16))
    print('optimal expected FDP in bin relaxation',obj.str(16))


if __name__=='__main__':
    verify()

"""Fixed-point upper certificate with the full three-true bin marginal."""
from itertools import product,combinations_with_replacement
from functools import lru_cache
from flint import arb,acb,fmpq
from obstruction import C,cut,z,column


@lru_cache(None)
def triple(i,j,k):
    if i==0:return arb(0)
    if k==6:return C(i,j)
    x,y,t=z[i],z[j],z[k]
    def derivative(r,analytic):
        d=1-r*r
        s=(2*(1-r)*(1+2*r)/(1+r)).sqrt(analytic=analytic)
        def term(u,v,w):
            cdf=(1+((w-r*(u+v)/(1+r))/s).erf())/2
            return (-(u*u+v*v-2*r*u*v)/(2*d)).exp()*cdf
        return (term(x,y,t)+term(x,t,y)+term(y,t,x))/d.sqrt(analytic=analytic)
    return cut[i]*cut[j]*cut[k]+acb.integral(derivative,0,arb(3)/5).real/(2*arb.pi())


def verify():
    coeff=[120,670,430,380,350,240,1070,1860,1860,1860,1530,590,1380,1380,1050,
           660,1230,900,570,810,240,475,1650,1650,1650,1320,1770,1380,1380,720,
           670,1230,570,570,480,240,380,510,480,480,1190,750,90,330,0,0,360,270,
           0,306,0,0,96,0,0,0,15,-355,-115,-65,-35,75]
    bins=range(1,7)
    rows=list(combinations_with_replacement(bins,3))
    for off in (1,0):
        for b in combinations_with_replacement(bins,4):
            lhs,payoff=column(b,off)
            v=sum(t*m*6 for t,m in zip(coeff[-6:],lhs[-6:]))
            for w,(i,j,k) in zip(coeff,rows):
                v+=w*b.count(i)*(b.count(j)-(i==j))*(b.count(k)-(i==k)-(j==k))
            if fmpq(v,24*120)<payoff:raise ArithmeticError((b,off))
    val=arb(0)
    for w,cell in zip(coeff,rows):
        for e in product((0,1),repeat=3):
            idx=sorted(x-y for x,y in zip(cell,e))
            val+=w*(-1)**sum(e)*triple(*idx)
    for i,w in enumerate(coeff[-6:],1):
        val+=w*(C(i,4,True)-C(i-1,4,True))
    val/=120
    if not arb('.04399235')<val<arb('.04399238'):raise ArithmeticError(val)
    print('PASS, 252 dual inequalities')
    print('upper bound with true triple and alternative pair',val.str(16))


if __name__=='__main__':
    verify()

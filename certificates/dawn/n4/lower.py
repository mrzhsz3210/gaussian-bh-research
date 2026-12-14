"""Direct FDP enumeration and a Hermite certificate for two duplicated null pairs."""
from flint import arb,ctx
from itertools import product
from fractions import Fraction as F
assert __debug__
ctx.prec=256
def fdp(i,j,a,b):
    bins=[i,i,j,j,a,b]
    r=max([0]+[k for k,v in enumerate(sorted(bins),1) if v<k])
    return F(sum(v<r for v in bins[:4]),max(1,r))

def quat(i):return (arb(i)/60-1).erfinv()*arb(2).sqrt()

def projections(N):
    z=[quat(i) for i in range(1,7)]
    phi=[(-x*x/2).exp()/(2*arb.pi()).sqrt()for x in z]
    yield [arb(k)/120 for k in (1,1,1,1,1,1,114)]
    h=[arb(1)]*6
    prev=[arb(0)]*6
    for k in range(1,N+1):
        s=arb(k).sqrt()
        w=[0]+[-a*b/s for a,b in zip(phi,h)]+[0]
        yield [b-a for a,b in zip(w,w[1:])]
        h,prev=[(a*b-arb(k-1).sqrt()*c)/s for a,b,c in zip(z,h,prev)],h

def check():
    N=128
    rho=-arb(465724564989442865)/10**18
    assert -1<rho<0
    alt=[6,6,3,3,3,3,3]
    coeff=[(i,j,int(60*fdp(i,j,alt[i],alt[j])))for i,j in product(range(7),repeat=2)]
    assert all(F(c,60)==fdp(i,j,alt[i],alt[j]) for i,j,c in coeff)
    total=0
    for k,v in enumerate(projections(N)):
        total+=rho**k*sum(c*v[i]*v[j]for i,j,c in coeff)/60
    tail=7*abs(rho)**(N+1)
    lo=arb('0.05000674928594084519411997')
    hi=lo+arb(1)/10**26
    assert total-tail>lo and total+tail<hi
    print('rho',rho,'sum',total,'tail',tail)
    print('PASS 49 states, FDR in (0.05000674928594084519411997, 0.05000674928594084519411998)')
if __name__=='__main__':check()

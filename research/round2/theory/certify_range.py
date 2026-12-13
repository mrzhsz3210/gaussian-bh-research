"""Interval extension of the three-pair comparison over finite Gaussian tail levels."""
from functools import lru_cache
from flint import arb
from fractions import Fraction as F
from collections import Counter
from certify_pair import check, cdf_grid, compressed_table, geometry, up, pointwise
from certify_pair import S, LIMIT, require
import numpy as np


@lru_cache(5)
def endpoint(k):
    h=(arb(k)/1000/arb(2).sqrt()).erfc()/2
    z={i:-(2*i*h).erfcinv()*arb(2).sqrt() for i in range(1,5)}
    return h,z,*cdf_grid(z,h)


def pad(h,z,h2):
    # h >= h2. Linear interpolation in 1/h has the Green function error bound.
    err=np.zeros((6,6,1),dtype=np.int64)
    D=(h/h2).log()
    lamb={i:(-z[i]*z[i]/2).exp()/(i*h*(2*arb.pi()).sqrt()) for i in z}
    for i in z:
        for j in z:
            x=-(z[i]+z[j])/2
            L=(lamb[i]*lamb[j]).sqrt()
            delta=abs(z[j]-z[i])
            c=(arb(i*j)/(2*arb.pi()*arb(1).exp())).sqrt()
            bound=c*(2/(L*x)+(2*delta).max(delta*delta/x)/(2*L**3))
            err[i,j]=up(bound*D*D/8)
    return err


def run(start,stop):
    h,z,lo,hi=endpoint(start)
    h2,_,lo2,hi2=endpoint(stop)
    err=pad(h,z,h2)
    table=np.maximum(compressed_table(lo-err,hi+err,up(4*h)),
                     compressed_table(lo2-err,hi2+err,up(4*h)))
    return check(table,*geometry(z,h))


def part(k):
    a,b,d=k
    return [(i,min(b,i+d),run(i,min(b,i+d))) for i in range(a,b,d)]


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    pointwise()
    require(4*endpoint(2240)[0] > arb(1)/20, "coverage of q=0.05")
    intervals=[]
    for a,b,d in [(2240,2380,10),(2380,2600,20),(2600,3000,25),(3000,10000,40)]:
        intervals.extend((i,min(i+5*d,b),d) for i in range(a,b,5*d))
    start=2240
    totals=Counter()
    n=0
    with ProcessPoolExecutor(max_workers=9) as pool:
        for results in pool.map(part,intervals):
            for i,j,counts in results:
                require(i==start and i<j,(start,i,j))
                print(f"z in [{i}/1000,{j}/1000]",dict(counts),flush=True)
                n+=1
                totals.update(counts)
                start=j
    require(start==10000,start)
    print("PASS",n,"intervals",sum(totals.values()),"terminal boxes",dict(totals))
    print("2.24 <= z <= 10, FDR/(q/4) <=",F(LIMIT,S))

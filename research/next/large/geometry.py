from itertools import combinations_with_replacement as cr, combinations
from math import lcm
from fractions import Fraction as F
from functools import lru_cache
import numpy as np

S=10**7
@lru_cache(None)
def grid(K,q):
    cuts=[F(j)*q/K for j in range(1,K+1)]
    a=sorted({F(0),F(1),*cuts,*(1-x for x in cuts)})
    bins=tuple(1+sum(c<=x for c in cuts) for x in a[:-1])
    return a,bins

@lru_cache(None)
def mapping(d):
    ij=[(i,j) for i in range(d) for j in range(i,d-i)]
    ix,iy=np.array(ij).T
    t=np.zeros((d,d),np.int16)
    t[ix,iy]=t[iy,ix]=t[d-1-ix,d-1-iy]=t[d-1-iy,d-1-ix]=np.arange(len(ij))
    assert np.array_equal(t,t.T) and np.array_equal(t,t[::-1,::-1])
    return t,len(ij)

@lru_cache(6)
def states(K,n,bins,split):
    d=len(bins)
    if split:
        g=np.array(list(cr(range(d),2)),dtype=np.int16)
        h=np.array(list(cr(range(d),n-2)),dtype=np.int16)
        V=np.column_stack([np.repeat(g,len(h),0),np.tile(h,(len(g),1))])
    else:
        V=np.array(list(cr(range(d),n)),dtype=np.int16)
    Z=np.sort(V,axis=1)
    mask=Z[:,0]+Z[:,-1]<=d-1
    V,Z=V[mask],Z[mask]
    j=np.arange(1,n+1)
    def oracle(x):
        v=np.array(bins)[x]
        r=np.maximum(j,v)
        return ((420*j//r)*(r<=j+K-n)).max(axis=1)
    score=oracle(Z)+oracle(d-1-Z[:,::-1])
    table,size=mapping(d)
    edges=list(combinations(range(n),2))
    if split:
        loc=[(i>=2)+(j>=2) for i,j in edges]
        parts=3
    else:
        loc=[0]*len(edges)
        parts=1
    tags=np.array([table[V[:,i],V[:,j]]+k*size for (i,j),k in zip(edges,loc)],dtype=np.int16)
    mult=lcm(*(loc.count(k) for k in range(parts)))
    factors=np.array([mult//loc.count(k) for k in loc])
    return score,tags,factors,mult,parts

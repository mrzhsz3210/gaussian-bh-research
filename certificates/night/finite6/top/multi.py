"""Exact ordered counts for the reflected trivariate comparison."""
from itertools import combinations_with_replacement as multisets,permutations
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from math import comb,lcm
import numpy as np

SCALE=10**6

def edges(K,q):
    return [F(0)]+sorted([j*q/K for j in range(1,K+1)]+[1-j*q/K for j in range(1,K+1)])+[F(1)]

def lower(K,q):
    return min(3*q-1,q*F(K+K//2,K),F(1))

@cache
def basis(K):
    D=2*K+1
    return tuple(t for t in multisets(range(1,D+1),3)
                 if t<=tuple(sorted(D-v if v<D else D for v in t)))

def labels(K,q):
    # When cuts coincide, evaluate the bin labels from just below q.
    if (K/q).denominator==1:q=K/(K/q+F(1,2))
    return tuple(int(K*t//q)+1 for t in edges(K,q)[:-1])

def states(K,n,q):
    D=2*K+1
    c=np.array(labels(K,q))
    L=lcm(*range(1,K+1))
    j=np.arange(1,n+1)
    b=np.array(list(multisets(range(D),n)))
    b=b[b[:,0]+b[:,-1]<D]
    def oracle(x):
        r=np.maximum(j,c[x])
        return (L*j//r*(r<=j+K-n)).max(axis=1)
    y=oracle(b)+oracle(D-1-b[:,::-1])
    a,c1,d=np.array(basis(K)).T
    def ordered(x):
        num=(x[:,:,None]<np.arange(D+1)).sum(axis=1,dtype=np.int16)
        return num[:,a]*(num[:,c1]-1)*(num[:,d]-2)
    R=ordered(b)+ordered(D-1-b)
    return R,y

def read(K,path):
    with Path(path).open() as f:
        l,r,N=map(int,next(f).split())
        p=list(map(int,next(f).split()))
        assert f.read().strip()==''
    assert len(p)==len(basis(K)) and sum(map(abs,p))<=200*SCALE
    return F(l,N),F(r,N),np.array(p,dtype=np.int64)

def verify(K,path,group=None):
    l,r,p=read(K,path)
    assert K in (5,6,7)
    assert F(1,2)<l<r<=F(K,K+K//2)
    L=lcm(*range(1,K+1))
    assert F(2,K)*sum(F(1,i) for i in range(1,K+1))<lower(K,l)/l
    if group is None:group=range(3,K)
    for n in group:
        R,y=states(K,n,r)
        v=(L//6)*(R@p)-comb(n,3)*y*SCALE
        assert min(v)>=0
        print('PASS n',n,'states',len(v),'min margin',min(v),flush=True)
    return l,r,p


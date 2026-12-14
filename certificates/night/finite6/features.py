"""Floating point trials only. Trivariate grid and BH bin states."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'advance'/'one'))
from probe import np,sp,linprog,ndtri,roots_legendre,table,allowed
from itertools import combinations_with_replacement as comb, combinations, product
from functools import lru_cache

h=1/120
p=np.arange(1,7)*h
d=7
def tagged(matrix,m):
    z=matrix.reshape(-1,d**m)
    y,index=np.unique(np.sort(np.array(list(product(range(d),repeat=m))),axis=1),axis=0,return_inverse=True)
    return z@np.eye(len(y))[index.ravel()]

def vec(n,m):
    bins=np.array(list(comb(range(d),n)))
    V=np.zeros((len(bins),d**m))
    for idx in combinations(range(n),m):
        msel=bins[:,idx]@(d**np.arange(m))
        V[np.arange(len(V)),msel]+=1
    return bins,tagged(V,m)/len(list(combinations(range(n),m)))

def payoff(n,gates):
    bins,triple=vec(n,3)
    edge=vec(n,2)[1]
    single=vec(n,1)[1]
    gates=np.array(gates)
    scores=[]
    for s in product(range(d),repeat=6-n):
        z=np.sort(np.column_stack([bins,np.tile(s,(len(bins),1))]))
        r=((z<np.arange(1,7))*np.arange(1,7)).max(1)
        f=(bins<r[:,None]).sum(1)/np.maximum(1,r)
        scores.append((s,f))
    ret=[]
    for mask in product(range(len(gates)+1),repeat=6-n):
        f=np.maximum.reduce([v for s,v in scores if tuple(sum((np.array(s)>=k) for k in gates))==mask])
        ret.append(f)
    return triple,edge,single,np.array(ret).ravel()

@lru_cache(None)
def triple_grid(n):
    g=allowed(n)
    T=np.vstack([tagged(table(G/n,[p,p,p],n=44),3) for G in np.array_split(g,len(g)//200+1)])
    return g,T


"""Find candidate distributions. The proof uses only verify.py and weights.txt."""
from math import comb
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

def partitions(n,d,cap):
    if n==0:
        if d==0:
            yield ()
        return
    for x in range((d+n-1)//n,min(cap,d)+1):
        for tail in partitions(n-1,d-x,x):
            yield (x,)+tail

def types(n,d):
    if n<=9:
        return list(partitions(n,d,d))
    # Two unconstrained coordinates and ones, or repeated layers.
    pool=set()
    for m in range(1,d+1):
        for k in range(min(n-2,d-m)+1):
            pool.add(tuple(sorted([d-k-m,m]+[1]*k+[0]*(n-2-k),reverse=True)))
        for k in range(1,min(n-1,d//m)+1):
            for x in (0,1):
                r=d-k*m-x*(n-1-k)
                if r>=0:
                    pool.add(tuple(sorted([r]+[m]*k+[x]*(n-1-k),reverse=True)))
    return sorted(pool)

def matrix(n,d,pool):
    # The coefficients of product(1 + y*x^v) fit in 16-bit digits for n<=11.
    def col(v):
        b=1
        for x in v:
            b+=b<<(16*(d+1+x))
        return b.to_bytes((n+1)*(d+1)*2,'little')
    p=np.frombuffer(b''.join(map(col,pool)),dtype='<u2').reshape(len(pool),n+1,d+1)
    p=np.cumsum(p[:,1:n,1:][:,:,::-1],axis=2)[:,:,::-1]
    j=np.arange(1,n)[:,None]
    t=np.arange(1,d+1)
    return (p/np.array([comb(n,k) for k in range(1,n)])[:,None]-j/(j+t)).reshape(len(pool),-1).T

def solve(n,K):
    pool=types(n,K-n)
    A=matrix(n,K-n,pool)
    p=len(pool)
    result=linprog(np.r_[np.zeros(p),-1],np.c_[-A,np.ones(len(A))],np.zeros(len(A)),
                   np.r_[np.ones(p),0][None,:],[1],bounds=(0,None),method='highs-ds')
    if not result.success:
        raise ValueError(result.message)
    w=result.x[:-1]*10**6
    v=np.floor(w).astype(int)
    v[np.argsort(v-w)[:10**6-v.sum()]]+=1
    if min(A@v)<=0:
        raise ValueError('rounded candidate failed')
    for k,x in zip(v,pool):
        if k>0:
            yield (n,K,int(k),*(r+1 for r in x))

if __name__=='__main__':
    with Path('candidate.txt').open('w',encoding='ascii') as f:
        for n,K in enumerate([11,16,20,25,30,36,41,47],4):
            for row in solve(n,K):
                print(*row,file=f)

"""Numerical construction only. check.py verifies the integer output independently."""
import numpy as np
from math import comb
from scipy.optimize import linprog
from pathlib import Path
from fractions import Fraction as F

def candidates(n,K):
    for t in range(2,K//n+1):
        for k in range(1,n):
            # k raised coordinates, one of which absorbs any remainder
            for m in range(t+1,(K-(n-k)*t)//k+1):
                yield ((K-(n-k)*t-(k-1)*m,)+(m,)*(k-1)+(t,)*(n-k))
                if k==1:break
        for m in range(t+1,K-(n-1)*t+1):
            b,r=divmod(K-m,n-1)
            if b>=t and m>=b+bool(r):
                yield (m,)+(b+1,)*r+(b,)*(n-1-r)

def dist(n,K,x):
    A=np.zeros((n+1,K+1),np.int64)
    A[0,0]=1
    for i,p in enumerate(x):
        A[1:i+2,p:]+=A[:i+1,:-p]
    return np.cumsum(A[:0:-1,::-1],axis=1)[::-1,::-1][:-1]/np.array([comb(n,k) for k in range(1,n)])[:,None]

def solve(n):
    M=(n+1)**2//4+2-n%2
    K=M+n-1
    vals=sorted({x+(1,)*b for b in range(4 if n==12 else 1) for x in candidates(n-b,K-b)})
    fixed=np.zeros((n-1,K+1))
    for k in range(n-1):
        p=F(n,M-k)-(F(n,M-k+1) if k else 0)
        fixed+=float(p)*dist(n,K,(M-k,)+(2,)*k+(1,)*(n-1-k))
    req=np.arange(1,n)[:,None]/np.arange(1,K+2)[None,:]
    j,r=np.where((np.arange(K+1)[None,:]>np.arange(1,n)[:,None])&(np.arange(K+1)[None,:]<M+np.arange(1,n)[:,None]))
    d=(req[j,r-1]-fixed[j,r])/(1-n/(M-n+2))
    A=np.array([dist(n,K,x)[j,r] for x in vals]).T
    keep=(A.max(axis=1)>A.min(axis=1))
    if np.max(d[~keep]-A[~keep,0])>1.e-12:return None
    A=A[keep]
    d=d[keep]
    lp=linprog(np.r_[np.zeros(len(vals)),-1.],A_ub=np.c_[-A,np.ones(len(A))],b_ub=-d,A_eq=[np.r_[np.ones(len(vals)),0.]],b_eq=[1.],bounds=(0,None))
    if not lp.success:return None
    print(n,len(vals),round(-lp.fun,10),np.sum(lp.x[:-1]>0),flush=True)
    numbers=np.rint(lp.x[:-1]*10**10).astype(np.int64)
    return ''.join(' '.join(map(str,(v,*x)))+'\n' for v,x in zip(numbers,vals) if v>0)
if __name__=='__main__':
    text=''
    for n in range(12,32):
        sol=solve(n)
        if not sol: print('failed',n,flush=True)
        else:text+=sol
    Path('weights.txt').write_text(text,encoding='ascii')

"""Exploratory optimization over a rank two Gaussian family. Not a certificate."""
import numpy as np
from scipy.special import ndtr,ndtri,roots_legendre
from scipy.optimize import minimize
from itertools import product
from functools import lru_cache

def f(i,j,k,early):
    v=[i,i,j,j,k]
    bins=sorted(v+[2 if early else 4 if i>2 else 8,4 if j>2 else 8])
    r=max([0]+[l for l,x in enumerate(bins,1) if x<=l])
    return sum(x<=r for x in v)/max(r,1)
def table(i):
    g=np.array([[f(i,j,k,i==9) for k in range(1,9)] for j in range(1,9)])
    g[:,:7]-=g[:,1:8]
    g[:7]-=g[1:8]
    return g
g=np.array([table(i) for i in range(1,10)])
@lru_cache(None)
def gl(n):
    return roots_legendre(n)
def calc(q,params,n=24):
    a,b,c=params
    z=-ndtri(q*np.arange(1,8)/7)
    if abs(a)>=1 or abs(b)>=1 or c>=z[-1]:return -2
    cut=np.r_[max(-12,-z[0]-4),c,z[::-1],z[0]+4]
    cut.sort()
    t,u=gl(n)
    x=(cut[:-1,None]+cut[1:,None])/2+np.diff(cut)[:,None]*t/2
    p=np.exp(-x*x/2)*np.diff(cut)[:,None]*u/2/np.sqrt(2*np.pi)/q
    v=ndtr((a*x[:,:,None]-z)/np.sqrt(1-a*a))
    w=ndtr((b*x[:,:,None]-z)/np.sqrt(1-b*b))
    F=g[::-1]
    payoff=F[:,7,7,None]+(v*F[:,None,:7,7]).sum(2)+(w*F[:,None,7,:7]).sum(2)
    for i,j,k in zip(*np.nonzero(F[:,:7,:7])):
        payoff[i]+=F[i,j,k]*np.maximum(v[i,:,j]+w[i,:,k]-1,0)
    return np.sum(p*payoff)
if __name__=='__main__':
    for d in [50,30,20,16,14,12,10,9,8,7,6,5,4,3,2]:
        q=10.**(-d)
        z=-ndtri(q/7)
        p0=[max(.2,np.cos(7/z)),max(.1,np.cos(10/z)),max(-1,z-50/z)]
        results=[]
        for p in [p0,[.6,.3,.2*z],[.4,.15,.1*z]]:
            r=minimize(lambda v:-calc(q,v,36),p,method='Nelder-Mead',options={'maxiter':300})
            results.append((calc(q,r.x,120),r.x))
        val,x=max(results,key=lambda v:v[0])
        print(d,round(z,3),np.round(x,5),round(val,10),flush=True)

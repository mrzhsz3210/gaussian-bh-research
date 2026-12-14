"""Exploration of negative equicorrelation with weights all equal."""
from math import comb
from scipy.special import ndtr, ndtri, roots_legendre
from scipy.optimize import minimize_scalar
import numpy as np

def simes(F):
    K=len(F)
    a=[1]*(K+1)
    for i in reversed(range(K)):
        a[i]=1-sum(comb(K-i,j-i)*F[j-1]**(j-i)*a[j] for j in range(i+1,K+1))
    return 1-a[0]

def solve(q,K,n=192):
    x,w=roots_legendre(n)
    z=ndtri(np.arange(1,K+1)*q/K)[:,None]
    t=(x+1)*13
    p=w*26/np.sqrt(2*np.pi)*np.exp(-t*t/2)
    def obj(r):
        f=ndtr((z-1j*t*np.sqrt(-r))/np.sqrt(1-r))
        return -simes(f).real@p
    r=minimize_scalar(obj,bounds=(-.97/(K-1),0),method='bounded')
    return r.x,-r.fun
if __name__=="__main__":
    for q in [.001,.01,.025,.05,.1,.15,.2,.3,.4,.5,.55,.6,.62]:
        print(q,*[f'{k} ({r:.6f}) {p:.12f}' for k in [2,3,6] for (r,p) in [solve(q,k)]])

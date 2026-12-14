"""Integrated limiting payoff for K=7, monotone alternatives, a single common extreme cluster."""
import numpy as np
from scipy.optimize import differential_evolution
from scipy.special import roots_legendre
from itertools import combinations

def nodes(rank=1,n=48):
    # Direct quadrature of a shifted normal on a compact interval.
    x,w=roots_legendre(n)
    x=9*x
    w=w*9*np.exp(-x*x/2)/np.sqrt(2*np.pi)
    if rank==1:return x[:,None],w
    return np.array(np.meshgrid(x,x)).reshape(2,-1).T,np.outer(w,w).ravel()


def weights(x,a):
    return np.exp(x@a.T-0.5*np.sum(a*a,axis=1))


def intervals(x,w,true,mults,nalt):
    n=sum(mults)
    y=weights(x,true)
    order=np.argsort(-y,axis=1)
    j=np.cumsum(np.array(mults)[order],axis=1)
    y=np.take_along_axis(y,order,axis=1)
    thresholds=(j[:,None,:]+np.arange(nalt+1)[None,:,None])*y[:,None,:]
    breaks=np.sort(thresholds.reshape(len(x),-1),axis=1)
    a=np.pad(breaks[:,:-1],((0,0),(1,0)))
    s=np.max((breaks[:,:,None,None]<=thresholds[:,None,:,:])*j[:,None,None,:],axis=-1)
    return a,breaks,s


def limit(x,w,true,mults,alts,cuts):
    nalt=len(alts)
    a,b,s=intervals(x,w,true,mults,nalt)
    y=weights(x,alts)
    inds=np.arange(1,nalt+1)
    thresholds=cuts[:,s[:,:,1:]+inds]*y.T[:,:,None,None]
    thresh=np.sort(thresholds,axis=0)
    z=thresh[inds-1,:,:,inds-1].transpose(1,2,0)
    # Allocate t according to largest feasible number of rejected alternatives.
    res=np.zeros_like(a)
    for k in range(nalt,0,-1):
        cut=z[:,:,k-1]
        res+=np.maximum(0,b-np.maximum(a,cut))*s[:,:,k]/(s[:,:,k]+k)
        b=np.minimum(b,cut)
    res+=np.maximum(0,b-a)*(s[:,:,0]>0)
    return w@res.sum(1)


def optimize(mult, m, rank=1, n=64,seed=78,iterations=100):
    # First alt defines the angular origin. Irrelevant cuts interpolated as steps.
    nodes0=nodes(rank,n)
    allowed=sorted({sum(s)+j for l in range(1,len(mult)+1) for s in combinations(mult,l) for j in range(1,m+1)})
    size=(len(mult)+m-1)*rank
    def decode(p):
        t=p[:len(mult)*rank].reshape(len(mult),rank)
        a=np.vstack([np.zeros(rank),p[len(mult)*rank:size].reshape(m-1,rank)])
        c=np.zeros((m,sum(mult)+m+1))
        c[:,allowed]=np.sort(p[size:].reshape(m,-1),axis=1)[:,::-1]
        for k in range(c.shape[1]-1,0,-1):
            if k-1 not in allowed:c[:,k-1]=c[:,k]
        return t,a,c
    def fn(p):
        t,a,c=decode(p)
        return -limit(*nodes0,t,mult,a,c)
    res=differential_evolution(fn,[(-3.6,3.6)]*size+[(0,9)]*(len(allowed)*m),maxiter=iterations,popsize=8,polish=True,seed=seed,tol=1.e-6)
    t,a,c=decode(res.x)
    score=limit(*nodes(rank,n*3),t,mult,a,c)
    return -res.fun,score,t,a,c


if __name__=="__main__":
    for mult,m in [([2,3],2),([1,5],1),([2,4],1),([2,2,1],2),([3,3],1),([1,2,3],1),([1,1,4],1),([1,2,2],2),([2,2],3)]:
        print(mult,m, optimize(mult,m),flush=True)

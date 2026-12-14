"""Floating cutting planes for true-pair and true-alternative prices."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product
from functools import lru_cache
import numpy as np
from scipy.special import ndtr
from scipy.optimize import linprog

E=list(combinations(range(4),2))
K=range(1,7)
knots=sorted({F(i,j) for i in K for j in K if i<=j})
tt=np.array(knots,float)
alt=np.array(list(combinations_with_replacement(range(7,1,-1),2)))
profiles=np.array(list(combinations_with_replacement(range(1,8),4)))
flag=(alt[:,:,None]>np.arange(2,7)).sum(1)
cross=(profiles[:,:,None]<=np.arange(1,7)).sum(1)
used=(alt[:,:,None]<=np.arange(1,7)).sum(1)
rr=1+np.arange(6)
r=np.max(rr*((cross[:,None,:]+used[None,:,:])>=rr),axis=2)
fdp=np.take_along_axis(np.c_[np.zeros(len(cross),int),cross],r,axis=1)/np.maximum(r,1)
bins=np.array([np.bincount(p,minlength=8)[1:7] for p in profiles])

@lru_cache(None)
def vertices():
    points={(F(1),)}
    ratios=set(knots)|{1/t for t in knots}|{F(0)}
    for _ in range(3):
        points={tuple(sorted((*x,i*t),reverse=True))for x in points for i in x for t in ratios if i*t<=1}
    return sorted(points)

@lru_cache(None)
def design():
    W=np.array(vertices(),float)
    h=(W[:,:,None]*np.arange(1,7)).reshape(len(W),-1)
    order=h.argsort(1)
    width=np.diff(np.take_along_axis(h,order,axis=1),axis=1,prepend=0.)
    ids=np.ones((len(W),4),int)
    lookup=np.zeros((8,8,8,8),int)
    lookup[tuple(profiles.T)]=np.arange(len(profiles))
    pads=[]
    for j in range(24):
        pads.append(lookup[tuple(np.sort(ids,axis=1).T)])
        ids[np.arange(len(ids)),order[:,j]//6]+=1
    idx=np.stack(pads,axis=1)
    points=np.c_[W.sum(axis=1),sum(np.minimum(W[:,j,None],tt*W[:,i,None]) for i,j in E)]
    return width,idx,points

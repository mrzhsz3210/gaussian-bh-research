"""Floating-point probes only. None of the proof scripts imports this file."""
from itertools import combinations_with_replacement
import numpy as np
from scipy.special import ndtri,ndtr,roots_legendre
from scipy.optimize import linprog

h=.01
z=ndtri(np.arange(1,6)*h)
types=np.array(list(combinations_with_replacement(range(1,7),4)))
count=(types[:,:,None]==np.arange(1,7)).sum(1)
idx=np.array(list(combinations_with_replacement(range(6),3)))
triple=np.array([count[:,i]*(count[:,j]-(i==j))*(count[:,k]-int(i==k)-int(j==k))/24 for i,j,k in idx])
hit=np.any(types<=np.arange(1,5),axis=1)
j=np.max((types<=np.arange(2,6))*np.arange(1,5),axis=1)
out=np.where(j>=2,np.maximum(j/(j+1),hit),hit)
active=j/(j+1)


def conditional(x,r):
    p=ndtr((z[None,:]-r*x[:,None])/np.sqrt(1-r*r))
    return np.diff(np.pad(p,((0,0),(1,1)),constant_values=(0,1)),axis=1)


def probe(rho):
    x,w=roots_legendre(200)
    x=10*x
    p=conditional(x,np.sqrt(rho))
    T=np.prod(p[:,idx],axis=2).T@(10*w*np.exp(-x*x/2)/np.sqrt(2*np.pi))
    # A dual using a common coefficient on the single switch inequality.
    d=(2*np.exp(-z[0]**2/2)-np.exp(-z[1]**2/2))/h/np.sqrt(2*np.pi)
    def g(t):
        return 2*ndtr(d*t/(2*np.sqrt(np.maximum(1e-12,1-t*t))))-1
    t=np.linspace(np.sqrt((1+rho)/2),1,10001)
    G=np.max(g(t)+3*g(rho*t+np.sqrt((1-rho*rho)*(1-t*t))))
    W=np.r_[np.zeros(len(types)),count[:,1]-count[:,0]]
    A=np.vstack([np.tile(triple,(1,2)),W])
    c=np.r_[T,h*G]
    a=linprog(c,A_ub=-A.T,b_ub=-np.r_[out,active],bounds=[(None,None)]*56+[(0,None)],method='highs')
    if not a.success:raise ArithmeticError(a.message)
    # A different LP with the whole joint table for the rank-two cut.
    tau=np.sqrt((1+3*rho)/4)
    A=np.vstack([np.tile(triple,(1,2)),np.c_[count.T/4,np.zeros_like(count.T)]])
    vals=[]
    u,v=roots_legendre(64)
    for k in range(1,100,2):
        b=ndtri(k/1000)
        y=-10+(u+1)*(b+10)/2
        mass=conditional(y,tau).T@(v*(b+10)/2*np.exp(-y*y/2)/np.sqrt(2*np.pi))
        res=linprog(-np.r_[out,active],A_eq=A,b_eq=np.r_[T,mass],bounds=(0,None),method='highs')
        if not res.success:raise ArithmeticError(res.message)
        vals.append((-res.fun,k/1000))
    return a.fun,*max(vals)


if __name__=='__main__':
    print('truth rho, common switch LP, fixed direction cut LP, chosen cut')
    for k in range(6,13):
        print(f'{k/20:.2f}',*(f'{x:.8f}' for x in probe(k/20)))

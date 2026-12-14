"""Primal feasibility test for averaged three-coordinate margins. Float only."""
from itertools import combinations_with_replacement as comb
import numpy as np
from scipy.special import ndtr,ndtri,roots_legendre
from scipy.optimize import linprog
from scipy import sparse as sp

def table(angles,ps,n=28):
    # Three-way bin laws from a path of Gaussian correlation matrices.
    roots,weights=roots_legendre(n)
    knots=(1+roots)*.5
    r=np.cos(np.pi*angles)
    p=[np.r_[v,1.] for v in ps]
    z=[ndtri(v) for v in ps]
    T=np.einsum('i,j,k->ijk',*p)
    T=np.broadcast_to(T,(len(r),*T.shape)).copy()
    for k,(i,j) in enumerate(((1,2),(2,0),(0,1))):
        J=T.transpose(0,1+i,1+j,1+k)
        x,y=z[i][:,None],z[j][None,:]
        x1,x2=(x+y)**2/4,(x-y)**2/4
        for a,w in zip(knots,weights):
            t,s,u=(r[:,[k,j,i]]*(1-a*a)).T[:,:,None,None]
            p1=1+t
            p2=1-t
            den=(w*a*r[:,k,None,None]/(2*np.pi))*np.exp(-x1/p1-x2/p2)/np.sqrt(p1*p2)
            m=(s+u)/(2*p1)*(x+y)+(s-u)/(2*p2)*(x-y)
            std=np.sqrt((1-(s+u)**2/(2*p1)-(s-u)**2/(2*p2)).clip(min=1e-15))
            J[:,:-1,:-1,-1]+=den
            J[:,:-1,:-1,:-1]+=den[:,:,:,None]*ndtr((z[k]-m[:,:,:,None])/std[:,:,:,None])
    for ax in range(1,4):T=np.diff(T,axis=ax,prepend=0.)
    return T

def stats(T,d=3):
    idx=np.asarray(list(comb(range(6),d)))
    out=np.zeros((len(T),len(idx)))
    for x in np.ndindex(*(6,)*d):
        pos=np.where((idx==sorted(x)).all(axis=1))[0][0]
        out[:,pos]+=T[(slice(None),*x)]
    return out

def vectors(size):
    bins=np.array(list(comb(range(6),4)))
    idx=np.array(list(comb(range(6),size)))
    A=np.zeros((len(bins),len(idx)))
    from itertools import combinations
    for i in combinations(range(4),size):
        A+=(bins[:,None,list(i)]==idx[None]).all(axis=2)
    A/=A.sum(axis=1)[:,None]
    return bins,A
bins,B=vectors(3)
_,C=vectors(2)
pass0=np.any(bins<np.arange(1,5),axis=1)
j=np.max((bins<np.arange(2,6))*np.arange(1,5),axis=1)
act=j/(j+1)
off=np.maximum(pass0,np.where(j>=2,act,0))
def allowed(n):
    return np.array([u for u in comb(range(n+1),3) if 2*u[2]<=sum(u)<=2*n])
def setup(n,q=.05):
    G=allowed(n)
    H=np.array([(i,j,k) for i in range(n+1) for j,k in comb(range(n+1),2) if abs(k-j)<=i<=min(j+k,2*n-j-k)])
    p=q*np.arange(1,6)/5
    F=stats(table(G/n,[p,p,p]))
    return G,H,p,F

def opt(n,ctx,c,cap=0,psd=True,scale=.01,full=False):
    G,H,p,F=ctx
    H=H[H[:,1]>=cap]
    Z=stats(table(H[:,[2,1,0]]/n,[p,p,np.array([c])])[:,:,:,0],2)
    T,U=len(G),len(H)
    A=sp.bmat([[np.tile(B,(2,1)).T,-F.T,None],
               [np.vstack((C,C*0)).T,None,-Z.T],
               [None,(np.eye(n+1)[G].mean(axis=1)).T,-np.eye(n+1)[H[:,0]].T],
               [np.ones((1,2*len(B))),None,None]],format='csr')
    target=np.zeros(A.shape[0])
    target[-1]=1/scale
    Ub,rhs=None,None
    if psd:
        r,t,x=np.cos(H*np.pi/n).T
        e=(t+x)/2
        m=np.arange(.025,1.01,.05)[:,None]
        arr=8*m*e-4*m*m-1-3*r
        Ub=sp.hstack([sp.csr_matrix((len(arr),2*len(B)+T)),sp.csr_matrix(arr)])
        rhs=np.zeros(len(arr))
    obj=np.r_[-off,-act,np.zeros(U+T)]
    result=linprog(obj,A_eq=A,b_eq=target,A_ub=Ub,b_ub=rhs,options={'primal_feasibility_tolerance':1e-7,'dual_feasibility_tolerance':1e-7})
    if not result.success:raise ValueError(result.message)
    if full:
        for D,w in ((G,result.x[-T-U:-U]),(H,result.x[-U:])):
            print([(list(map(int,d)),round(y*scale,4)) for d,y in zip(D,w) if y*scale>.001])
    return -result.fun*scale

if __name__=='__main__':
    n=12
    ctx=setup(n)
    for c in [.001,.003,.007,.01,.015,.02,.03,.04,.05,.06,.08,.1,.2,.5,.95]:
        print(c,opt(n,ctx,c,full=(c==.03)),flush=True)


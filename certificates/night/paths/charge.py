from twofit import *
from design import alt
@lru_cache(None)
def shared(t):
    V,w,idx,P,ord=setup()
    best=np.zeros((len(V),21))
    a,b,c,d,u=t
    A=a*pay(1)/4+b*pay(2)/8
    B=c*pay(1)/4+d*pay(2)/8
    for k in range(24):
        i,j,l,m=ord[:,k].T-1
        best+=w[:,k,None]*(fdp[idx[:,k]]-A[i]-A[j]-B[l]-B[m]-(u/24)*(alt.min(1)>3))
        lo=0
        for v in range(6):
            hi=lo+6-v
            best[:,lo:hi]=np.maximum.accumulate(best[:,lo:hi],axis=1)
            if v:best[:,lo:hi]=np.maximum(best[:,lo:hi],best[:,lo-(6-v):lo])
            lo=hi
    return best[:,-1]-V[:,:2].sum(1)*(1-(a+b)/4)-V[:,2:].sum(1)*(1-(c+d)/4)

from design import *
from scipy.optimize import linprog
from scipy import sparse as sp
def B(d):
    d=np.maximum(1e-8,np.asarray(d)[...,None])
    u=tt
    return 2*(ndtr(np.log(u)/d-d/2)+u*ndtr(-np.log(u)/d-d/2)-u*ndtr(-d/2))
def pay(m):
    a=(np.arange(1,8)[:,None]<=rr).astype(int)*m
    r=np.max(rr*((a[:,None,:]+used[None,:,:])>=rr),axis=2)
    return np.take_along_axis(np.c_[np.zeros(7,int),a],r,axis=1)/np.maximum(r,1)
def rate(m):
    a=pay(m)
    return a[profiles-1].transpose(0,2,1)
@lru_cache(None)
def setup():
    w,idx,_=design()
    inp=np.array(vertices(),float)
    seen=set()
    lookup=[]
    order=[]
    for ids in combinations(range(4),2):
        js=ids+tuple(i for i in range(4) if i not in ids)
        for k,a in enumerate(inp):
            x=tuple(a[j] for j in js)
            if x not in seen:
                seen.add(x);lookup.append(k);order.append(js)
    a=inp[lookup]
    pick=np.array(order)
    W=np.take_along_axis(a,pick,axis=1)
    def cut(i,j):
        x,y=W[:,i,None],W[:,j,None]
        return np.minimum(np.minimum(x,y),tt*np.maximum(x,y))
    P=np.c_[W[:,:2].sum(1),W[:,2:].sum(1),cut(0,1),cut(2,3),sum(cut(i,j)for i in [0,1]for j in [2,3])]
    def tilt(i,j):
        x,y=W[:,i,None],W[:,j,None]
        return np.minimum(x,tt[:-1]*y)-np.minimum(y,tt[:-1]*x)
    P=np.c_[P,sum(tilt(i,j) for i in [0,1] for j in [2,3])]
    profiles_ordered=np.take_along_axis(profiles[idx[lookup]],pick[:,None,:],axis=2)
    # For ties, widths zero or identical original bins.
    return W,w[lookup],idx[lookup],P,profiles_ordered
def fit(weight=(1.,0.,1.)):
    V,w,idx,P,ord=setup()
    best=np.zeros((len(V),21))
    x,y,z=weight
    a=x*pay(1)+y*pay(2)/2
    b=z*pay(1)
    for k in range(24):
        i,j,l,m=ord[:,k].T-1
        best+=w[:,k,None]*(fdp[idx[:,k]]-a[i]-a[j]-b[l]-b[m])
        lo=0
        for u in range(6):
            hi=lo+6-u
            best[:,lo:hi]=np.maximum.accumulate(best[:,lo:hi],axis=1)
            if u:best[:,lo:hi]=np.maximum(best[:,lo:hi],best[:,lo-(6-u):lo])
            lo=hi
    return best[:,-1]-V[:,:2].sum(1)*(1-x-y)-V[:,2:].sum(1)*(1-z)
def solve(price,d=.6,g=3.5):
    V,w,idx,P,ord=setup()
    weights=np.r_[2.,2.,B(d),B(g),4*B(g),np.zeros(11)]
    bounds=[(-5,5)]*2+([(-8,0)]*11+[(-8,8)])*3+[(-10,10)]*11
    res=linprog(weights,A_ub=-P,b_ub=-price,bounds=bounds)
    assert res.success
    return res.fun,res.x
if __name__=='__main__':
    import time
    for a in [(0,0,1),(.25,0,1),(.5,0,1),(.75,0,1),(1,0,1),(.6,.4,1),(0,1,1),(.75,.75,1),(1,.5,1)]:
        now=time.time()
        x=fit(a)
        vals=[solve(x,d)[0] for d in [.6,1,1.5,2.,2.5]]
        print(a,np.round(vals,4),round(time.time()-now,3),flush=True)



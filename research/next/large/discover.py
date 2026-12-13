"""Optional floating-point score search. Run verify.py separately for the proof."""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack,eye
from scipy.special import ndtri
from geometry import S, grid, mapping, states
from verify import levels, N
import json

def mass(a,res):
    d=len(a)-1
    z=ndtri(a[1:-1])
    u=z[None,None,:,None];v=z[None,None,None,:]
    x,w=np.polynomial.legendre.leggauss(10)
    t=(2*np.arange(res)[:,None]+x[None,:]+1)/(2*res)
    r=np.cos(np.pi*t)[:,:,None,None]
    weights=(np.exp(-.25*((u+v)**2/(1+r)+(u-v)**2/(1-r)))*w[None,:,None,None]).sum(axis=1)/(4*res)
    c=np.zeros((res+1,d+1,d+1))
    c[:,d,:]=c[:,:,d]=a
    c[0]=np.minimum.outer(a,a)
    c[1:,1:-1,1:-1]=c[0,1:-1,1:-1]-np.cumsum(weights,axis=0)
    c[-1]=np.maximum(0,np.add.outer(a,a)-1)
    return np.diff(np.diff(c,axis=1),axis=2)


def design(K,n,q,kind,den,split):
    a,bins=grid(K,q);d=len(bins)
    score,tags,fac,mult,parts=states(K,n,bins,kind=='close')
    table,size=mapping(d)
    A=mass(np.array(a,float),360)
    A=np.stack([A[:,table==i].sum(axis=1) for i in range(size)],1)
    m=parts*size
    ed=np.eye(size)[table]
    change=np.diff(np.diff(ed,axis=0),axis=1).reshape(-1,size)
    change=change[(np.abs(change).sum(axis=1)>0)]
    D=np.kron(np.eye(parts),change)
    X=np.zeros((361*parts,m+parts))
    for i in range(parts):
        start=i*361
        X[start:start+361,i*size:(i+1)*size]=A
        X[start:start+361,m+i]=-1
    if kind=='far':X=X[round(split*360):]
    if kind=='close':X=np.vstack([X[:1+round(split*360)],X[361:]])
    G=csr_matrix(np.r_[X,np.c_[D,np.zeros((len(D),parts))],np.c_[-D,np.zeros((len(D),parts))]])
    I=eye(len(D))
    G=hstack([G,vstack([csr_matrix((len(X),len(D))),-I,-I])])
    obj=np.r_[np.zeros(m),np.ones(parts),np.ones(len(D))/(2*den)]
    rhs=np.zeros(len(X)+2*len(D));base=score/840
    cut=np.arange(len(score)) if len(score)<5000 else np.linspace(0,len(score)-1,1500,dtype=int)
    nvar=len(obj)
    for k in range(100):
        rows=np.tile(np.arange(len(cut)),len(fac))
        a=np.repeat(-fac/mult,len(cut))
        C=coo_matrix((a,(rows,tags[:,cut].ravel())),shape=(len(cut),nvar)).tocsr()
        r=linprog(obj,vstack([G,C]),np.r_[rhs,-base[cut]],bounds=[(-2,2)]*m+[(None,None)]*parts+[(0,None)]*len(D),method='highs',options={'dual_feasibility_tolerance':1e-8,'primal_feasibility_tolerance':1e-8})
        if not r.success:raise ValueError(r.message)
        W=r.x[:m]
        res=base-fac@W[tags]/mult
        if np.max(res)<5e-8:break
        picked=np.argsort(-res)[:500]
        cut=np.union1d(cut,picked[res[picked]>5e-8])
    shift=max(np.max(res),0)
    W=W.reshape(parts,size)
    W[0]+=shift+1e-8
    Z=np.ceil(W*S).astype(np.int64)
    assert np.all(840*(fac@Z.ravel()[tags])>=score*S*mult)
    return Z

if __name__=='__main__':
    data={}
    for K,qs in levels.items():
        for q in qs[1:]:
            tables={}
            for n in range(3,K):
                for mode in (['all'] if n<K-1 else ['far','close']):
                    w=design(K,n,q,mode,N,.1 if K==7 else .125)
                    tables[f'{n}_{mode}']=w.tolist()
            data[f'{K}_{q}']=tables
    with open('weights.json') as f:
        print('Matches stored scores:',json.load(f)==data)
    with open('candidate.json','w') as f:
        json.dump(data,f,separators=(',',':'))

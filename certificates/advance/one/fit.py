"""Primal dual feasibility of separable prices for one alternative. Exploratory."""
from probe import *
from itertools import product
def singles(n,ps,cs):
    x,y=ndtri(ps)[:,None],ndtri(cs)[None]
    a,b=roots_legendre(48)
    t=np.arange(-n//2,n//2+1)[:,None,None,None]*np.pi/(2*n)
    s=-np.sin(t*(a+1))
    v=ps[:,None]*cs[None]-t[:,:,:,0]*(np.exp(-((x+y)**2)[:,:,None]/(4*(1+s))-((x-y)**2)[:,:,None]/(4*(1-s)))@b)/(2*np.pi)
    v=np.concatenate([v,np.broadcast_to(cs,(len(v),1,len(cs)))],axis=1)
    v=np.concatenate([v[:,:,:1]*0,v,np.broadcast_to(np.r_[ps,1.][None,:,None],(len(v),6,1))],axis=2)
    return np.diff(v,axis=1,prepend=0).transpose(0,2,1)
D=vectors(1)[1]
def setup2(n,q=.05):
    G,_,p,F=setup(n,q)
    cuts=np.unique(np.clip(np.r_[q*np.array([.05,.1,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8,1,1.5,2,3,4,6,8,10]),.5,.8],.00001,.99999))
    return G,p,F,np.r_[0,cuts,1],singles(n,p,cuts)
def solve(n,P,cut,restr,size=4,full=False):
    G,p,F,cuts,S=P
    keep=G[:,0]>=cut
    G,F=G[keep],F[keep]
    U=[np.array(list(product(range(n+1),np.flatnonzero((cuts>=l)&(cuts<=r))))) for l,r in restr]
    Y=[S[x[:,0],x[:,1]] for x in U]
    ranks=size+1
    T=np.tile(B,(ranks,1))
    mass=np.ones((1,len(T)))
    first=np.vstack([T.T,mass])
    A=[[first,np.vstack((-F.T,np.zeros(len(G)))),*([None]*size)]]
    for k,u in enumerate(U):
        A.append([np.kron(np.arange(ranks)>k,D.T),None,*[-Y[l].T if k==l else None for l in range(size)]])
    for k in range(1,size):
        A.append([None,None,*[(1 if l==0 else -1)*np.eye(n+1)[U[l][:,0]].T if l in (0,k) else None for l in range(size)]])
    A.append([None,None,np.ones((1,len(U[0]))),*([None]*(size-1))])
    A=sp.bmat(A,format='csr')
    target=np.zeros(A.shape[0]);target[56]=target[-1]=1/p[0]
    w=np.arange(n+1)
    ang=np.cos(G*np.pi/n)
    t=np.cos(w*np.pi/n)
    # Schur powers and cap inequalities
    m=np.arange(.025,1.01,.05)[:,None]
    Z=np.vstack([np.hstack([-3*np.tile((ang**i).mean(1),(len(m),1)),8*m*t**i-4*m*m-1]) for i in (1,)])
    Z=np.vstack([Z,np.r_[np.zeros(len(G)),4*(2*w<cut)-1]])
    # average constraint over truth edges on pairwise caps
    for a in range(0):
        for ell in range(1,4):
            Z=np.vstack([Z,np.r_[-12*(G<=2*a).mean(1),8*ell*(w<=a)-ell*(ell+1)]])
    Ub=sp.hstack([sp.csr_matrix((len(Z),len(T))),Z[:,:len(G)],Z[:,len(G)+U[0][:,0]],sp.csr_matrix((len(Z),sum(map(len,U[1:]))))])
    obj=np.r_[np.concatenate([-np.where(j>=k,act,pass0) for k in range(1,size+1)]),-np.maximum(pass0,np.where(j>size,act,0)),np.zeros(A.shape[1]-len(T))]
    res=linprog(obj,A_eq=A,b_eq=target,A_ub=Ub,b_ub=np.zeros(len(Z)))
    if not res.success:raise ValueError(res.message)
    if full:
        print('Q',np.round(-res.eqlin.marginals[:56],4))
        print('S',np.round(-res.eqlin.marginals[57:63],4))
        print('R',[(i,round(float(-v),6)) for i,v in enumerate(res.ineqlin.marginals) if v<-1e-6])
        st=len(T)
        for d in [G,*U]:
            print([(list(map(int,h)),round(float(y*p[0]),4))for h,y in zip(d,res.x[st:st+len(d)]) if y*p[0]>.001])
            st+=len(d)
    return -res.fun
if __name__=='__main__':
    n=24
    P=setup2(n)
    print(P[3],P[4][n//2,3])
    for m in (4,5,6,7,8,9,10):
        for size in (1,):
            print(m,size,[round(solve(n,P,m,[(l,r)]+[(0,r)]*(size-1),size),5) for l,r in [(0,.02),(.02,.04),(.04,.065),(.065,.1),(.1,.3),(.3,1)]],flush=True)





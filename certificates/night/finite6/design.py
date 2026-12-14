from features import *
from pathlib import Path
from scipy.linalg import block_diag
from warnings import filterwarnings
filterwarnings('ignore',message='Unrecognized options detected')
SCALE=48000
def mixing(s):
    z=np.array(list(comb(range(7),s)))
    table=np.sort(np.array(list(product(range(7),repeat=s))),axis=1)
    a=np.eye(len(z))[np.argmax((table[:,None,:]==z[None,:,:]).all(axis=-1),axis=1)]
    a=a.reshape(*(7,)*s,-1)
    for i in range(s):a=-np.diff(a,axis=i,append=0)
    return a.reshape(-1,len(z))
reg=block_diag(mixing(3),mixing(2))
X,Y,_,loss=payoff(5,[2])
base=np.c_[np.tile(X,(2,1)),np.vstack((Y*0,Y))]
def hgrid(n,cut):
    return np.array([(i,j,k)for i in range(cut,n+1)for j,k in comb(range(n+1),2)if k-j<=i<=min(j+k,2*n-j-k)])

def gate_table(H,levels,ns=48,n=32):
    levels=np.array(levels)
    inner=levels[(levels>0)&(levels<1)]
    def gen(g):
        T=table(g[:,[2,1,0]]/n,[p,p,inner],n=ns)
        D=np.stack([tagged(y,2) for y in np.moveaxis(T,3,0)]).cumsum(axis=0)/h
        if levels[0]==0:D=np.vstack([D[:1]*0,D])
        if levels[-1]!=1:D=D[:-1]
        return D
    return np.concatenate([gen(g)for g in np.array_split(H,len(H)//120+1)],axis=1)

def setup(n,cut,levels,ns=48):
    g,T=triple_grid(n)
    sel=g[:,0]>=cut
    g,T=g[sel],T[sel]/h
    H=hgrid(n,cut)
    Z=gate_table(H,levels,ns,n)
    return g,T,H,Z,np.array(levels)
def data_cached(path,n,cut,levels,ns=48):
    if not Path(path).exists():
        np.savez(path,*setup(n,cut,levels,ns))
    with np.load(path) as f:
        return tuple(f[k] for k in f.keys())

def index(g,knots):
    sel=np.minimum(len(knots)-2,np.maximum(0,np.searchsorted(knots,g)-1))
    w=(g-knots[sel])/(knots[sel+1]-knots[sel])
    A=np.eye(len(knots))
    return A[sel]*(1-w)[...,None]+A[sel+1]*w[...,None]

def solve(data,cut,low,high,eps=.0001,knots=None,n=32,limit=6):
    g,T,H,Z,levels=data
    T=T[g[:,0]>=cut]; g=g[g[:,0]>=cut]
    Hsel=H[:,0]>=cut
    Z=Z[:,Hsel];H=H[Hsel]
    if knots is None:knots=np.unique(np.r_[np.arange(cut,n//2),np.arange(n//2,n+1,4),n])
    Z=Z[(levels>=low)&(levels<=high)]
    Z=Z.reshape(-1,28)
    x,y,z=np.cos(np.pi*H/n).T
    a=y.clip(0)**2;b=z.clip(0)**2
    M=((1-y*y)*a*a+(1-z*z)*b*b)/2+4*a*b*(x-y*z)
    E=index(g,knots).mean(axis=1)
    D=index(H[:,0],knots)
    d=len(knots)
    width=112+d+3
    extra=len(reg)
    regular=sp.csr_matrix(np.c_[reg,np.zeros((extra,width-112))])
    fixed=sp.bmat([
        [sp.csr_matrix(np.c_[-base,np.zeros((len(base),width-112))]),sp.csr_matrix((len(base),extra))],
        [regular,-sp.eye(extra)],
        [-regular,-sp.eye(extra)]],format='csr')
    bounds=[(-4,4)]*83+[(0,0)]+[(-limit,limit)]*28+[(0,0)]+[(-4,4)]*(d-1)+[(0,10)]+[(None,None)]*2+[(0,None)]*extra
    cost=np.r_[np.zeros(width-2),1,1,np.full(extra,eps)]
    choose1=set(np.linspace(0,len(g)-1,150,dtype=int))
    choose2=set(np.linspace(0,len(Z)-1,300,dtype=int))
    for _ in range(100):
        m=np.array(sorted(choose1));j=np.array(sorted(choose2));e=j%len(H)
        first=np.c_[T[m],np.zeros((len(m),28)),-E[m],np.zeros(len(m)),-np.ones(len(m)),np.zeros(len(m))]
        second=np.c_[np.zeros((len(j),84)),Z[j],D[e],M[e],np.zeros(len(j)),-np.ones(len(j))]
        A=sp.vstack([fixed,sp.hstack([sp.csr_matrix(np.vstack([first,second])),sp.csr_matrix((len(m)+len(j),extra))])],format='csr')
        sol=linprog(cost,A_ub=A,b_ub=np.r_[-loss,np.zeros(A.shape[0]-len(loss))],bounds=bounds,options={'threads':1})
        if not sol.success:raise ValueError(sol.message)
        w=sol.x
        a1=T@w[:84]-E@w[112:112+d]-w[width-2]
        a2=(Z@w[84:112]).reshape(-1,len(H))+D@w[112:112+d]+M*w[112+d]-w[width-1]
        if max(a1.max(),a2.max())<=1e-6:break
        if a1.max()>1e-6:choose1.update(np.argsort(a1)[-50:])
        if a2.max()>1e-6:choose2.update(np.argsort(a2.ravel())[-90:])
    else:raise ValueError('slow convergence')
    vals=np.ceil(w[:112]*SCALE-1e-5).astype(int)
    P=np.rint(w[112:112+d]*SCALE).astype(int)
    K=round(w[112+d]*SCALE)
    U=T@vals[:84]-E@P
    V=(Z@vals[84:]).reshape(-1,len(H))+D@P+M*K
    print(cut,low,high,'score',round((U.max()+V.max())/SCALE,6),'norm',np.round([sum(abs(mixing(k)@v))/SCALE for k,v in [(3,vals[:84]),(2,vals[84:])]],1),'U,V',round(U.max()),round(V.max()),'K',K,'stages',_+1,flush=True)
    return vals,P,K,knots,U,V
levels=np.unique(np.r_[0,np.arange(1,31)/600,np.arange(6,11)/100,.12,.15,.2,.25,.3,.4,.5,.6,.7,.8,.9,.95,.98,.99,1])
regions=[(0,.02),(.02,.03),(.03,.04),(.04,.05),(.05,.07),(.07,.1),(.1,.2),(.2,1)]
if __name__=='__main__':
    data=data_cached('candidate.npz',32,4,levels)
    for cut in [8,6,5,4]:
        for low,high in regions:
            solve(data,cut,low,high)



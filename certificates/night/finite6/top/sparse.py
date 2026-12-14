"""Search for trivariate prices with small sums of absolute coefficients."""
from multi import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,vstack
from warnings import filterwarnings
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'advance'/'one'))
from probe import table,allowed
filterwarnings('ignore',message='Unrecognized options detected')

def grid(K,q,n):
    e=np.array(edges(K,q)[1:-1],float)
    G=allowed(n)
    z=np.array([np.array(list(permutations(x)))-1 for x in basis(K)])
    def batch(g):
        values=table(g/n,[e]*3,n=36).cumsum(1).cumsum(2).cumsum(3)
        return values[:,z[:,:,0],z[:,:,1],z[:,:,2]].mean(axis=-1)
    T=np.vstack([batch(g) for g in np.array_split(G,len(G)//80+1)])
    return G,T

def search(K,data,q,eps=.0001,group=None):
    if group is None:group=range(3,K)
    G,T=data
    nr=len(T.T)
    L=lcm(*range(1,K+1))
    P=[states(K,n,q) for n in group]
    V=np.vstack([a/(12*comb(n,3)) for (a,b),n in zip(P,group)])
    y=np.concatenate([b/(2*L) for a,b in P])
    del P
    cost=np.r_[np.zeros(nr),1,np.ones(nr)*eps]
    margins=csr_matrix(np.c_[T,-np.ones(len(T)),np.zeros((len(T),nr))])
    I=np.eye(nr)
    regs=csr_matrix(np.vstack([np.c_[I,np.zeros(nr),-I],np.c_[-I,np.zeros(nr),-I]]))
    idx={*np.linspace(0,len(y)-1,200,dtype=int),int(y.argmax())}
    for k in range(50):
        used=np.array(sorted(idx))
        valid=csr_matrix(np.c_[-V[used],np.zeros((len(used),nr+1))])
        LP=vstack([valid,margins,regs],format='csr')
        sol=linprog(cost,A_ub=LP,b_ub=np.r_[-y[used],np.zeros(LP.shape[0]-len(used))],bounds=[(-4,4)]*nr+[(0,None)]*(nr+1),options={'threads':1})
        if not sol.success:raise ValueError(sol.message)
        r=y-V@sol.x[:nr]
        if r.max()<1e-6:break
        idx.update(np.argsort(r)[-200:])
    else:raise ValueError('slow')
    p=np.rint(sol.x[:nr]*SCALE).astype(np.int64)
    p[-1]+=max(0,int(np.ceil((y*SCALE-V@p).max()))+1)
    val=T@p/SCALE
    z=np.array(basis(K))
    sel=(z[:,2]!=2*K+1)&(p!=0)
    left=max((1+val.max())/3,val.max()*K/(K+K//2))
    print(K,q,eps,'score',round(val.max(),7),'left',round(left,7),'norm',round(abs(p).sum()/SCALE,2),'active',sum(p!=0),'T',sel.sum(),'arg',G[val.argmax()],flush=True)
    return p

def write(path,l,q,p):
    den=lcm(l.denominator,q.denominator)
    Path(path).write_text(f'{int(l*den)} {int(q*den)} {den}\n'+' '.join(map(str,p))+'\n')

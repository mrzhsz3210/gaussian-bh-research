"""Float candidate generation. No correctness decisions."""
from itertools import combinations_with_replacement as comb
from pathlib import Path
from scipy.optimize import linprog
from scipy.linalg import block_diag
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"close"))
from find import np,act,table,stats,diff,grouped
from fit import singles
from probe import off,sp,allowed

idx,prices=grouped()
D=np.array([np.eye(6)[list(a)].mean(0) for a in comb(range(6),3) for _ in range(6)])
E=np.tile(np.eye(6),(len(idx)//6,1))
penalty=np.unique(block_diag(diff,diff),axis=0)
scale=48000

def base():
    X=np.c_[np.tile(prices,(2,1)),np.kron(np.array([[0],[1]]),np.c_[D,E])]
    return X,np.r_[act[idx],off[idx]]

def optimize(pools,l,h,eps=.00004):
    X,w=base()
    d=len(penalty)
    offsets=[0,56,112,118]
    cost=np.r_[np.zeros(124),np.ones(4),np.full(d,eps)]
    A=sp.block_diag([X],format='csr')
    R=sp.csr_matrix(np.c_[penalty,np.zeros((d,16))])
    C=sp.bmat([[-A,sp.csr_matrix((len(X),4+d))]])
    E=sp.bmat([[R,-sp.eye(d)],[-R,-sp.eye(d)]])
    keep=[set(np.linspace(0,len(Y)-1,60,dtype=int)) for Y in pools]
    for _ in range(50):
        V=[Y[sorted(s)]for Y,s in zip(pools,keep)]
        W=-np.repeat(np.eye(4),list(map(len,V)),axis=0)
        D=sp.hstack([sp.block_diag(V),W,sp.csr_matrix((len(W),d))])
        Z=sp.vstack([C,D,E],format='csr')
        sol=linprog(cost,A_ub=Z,b_ub=np.r_[-np.array(w),np.zeros(Z.shape[0]-len(w))],
            bounds=([(-3,3)]*55+[(0,0)])*2+[(-3,3)]*12+[(None,None)]*4+[(0,None)]*d)
        if not sol.success:raise ValueError(sol.message)
        ok=True
        for j,(Y,s,u) in enumerate(zip(pools,keep,offsets)):
            v=Y@sol.x[u:u+Y.shape[1]]-sol.x[124+j]
            if v.max()>1e-6:
                s.update(np.argsort(v)[-20:])
                ok=False
        if ok:break
    c=np.ceil(sol.x[:124]*scale-1e-7).astype(np.int64)
    y=[c[:56],c[56:112],c[112:118],c[118:]]
    z=np.array([(f@v).max() for f,v in zip(pools,y)])
    slack=5.01*scale-z.sum()
    print(l,h,'score',round(z.sum()/scale,6),'targets',np.round(z,1),'gap',round(slack),flush=True)
    t=np.floor(z+slack*np.array([.34,.51,.07,.07])).astype(np.int64)
    return [[*y[0],0,t[0]],[*y[1],0,t[1]],[l,h,*y[2],0,0,t[2]],[l,h,*y[3],0,0,t[3]]]

def main():
    n=32
    g=allowed(n)
    g=g[(g[:,0]>=1)&(g[:,2]>=5)]
    extra=[(i/16,j/16,5) for i in range(16,81) for j in range(max(i,80-i),81)]
    extra+=[(1,t/8,k/8) for k in range(40,130) for t in range(k-8,k+1)]
    extra+=[(5,t/4,k/4) for k in range(20,77) for t in range(max(k-20,20),k+1)]
    extra+=[(i/8,i/8,i/8) for i in range(40,150)]
    g=np.unique(np.vstack([g,extra]),axis=0)
    p=np.arange(1,6)/100
    Y=100*np.concatenate([stats(table(t/n,[p,p,p],n=48)) for t in np.array_split(g,5)])
    c=np.unique(np.r_[np.arange(0,100001,500),np.arange(100000,200001,2500),np.arange(200000,1000001,10000)])
    V=100*singles(128,p,c[1:-1]/10**6)
    cuts=[0,25000,35000,40500,45500,51500,58000,65000,80000,100000,1000000]
    for k in (2,1):
        print("minimum",k)
        keep=(g==np.floor(g)).all(axis=1) if k==2 else np.ones(len(g),bool)
        rows=[]
        for l,h in zip(cuts,cuts[1:]):
            G=V[:,(c>=l)&(c<=h)].reshape(-1,6)
            rows.append(optimize([Y[keep&(g[:,0]>=5)],Y[keep&(g[:,0]>=k)&(g[:,0]<=5)],G,G],l,h))
        for name,array in zip(['leaves','center','leafgate','centergate'],zip(*rows)):
            Path(name+str(k)+'.txt').write_text(str(len(array))+'\n'+''.join(' '.join(map(str,x))+'\n' for x in array),encoding='utf8')
if __name__=='__main__':main()







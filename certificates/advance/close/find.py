"""Find candidates by floating point LP. Not part of the verification."""
from itertools import combinations_with_replacement as comb,product,combinations
import numpy as np
from scipy.optimize import linprog
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'one'))
from probe import stats,table,act,pass0,bins,B
tri=list(comb(range(6),3))
labels=[tri.index(tuple(sorted(b))) for b in product(range(6),repeat=3)]
diff=np.eye(56)[labels].reshape(6,6,6,56)
for ax in range(3):diff=-np.diff(diff,axis=ax,append=np.zeros(tuple(1 if i==ax else n for i,n in enumerate(diff.shape))))
diff=diff.reshape(-1,56)
def grouped():
    rows=[]
    for a in tri:
        for b in range(6):
            x=np.zeros((2,56))
            x[0,tri.index(a)]=1
            for c in combinations(a,2):
                x[1,tri.index(tuple(sorted(c+(b,))))]+=1/3
            rows.append((list(map(tuple,bins)).index(tuple(sorted(a+(b,)))),x.ravel()))
    return np.array([i for i,x in rows]),np.array([x for i,x in rows])
def obtain(Ys,A,H,eps):
    m=len(Ys)
    n=56*m
    rows=[np.c_[-A,np.zeros((len(A),m))]]
    for i,Y in enumerate(Ys):
        x=np.zeros((len(Y),n+m))
        x[:,56*i:56*(i+1)]=100*Y
        x[:,n+i]=-1
        rows.append(x)
    P=np.vstack(rows)
    d=np.kron(np.eye(m),diff)
    k=len(d)
    Z=np.c_[d,np.zeros((k,m))]
    mat=np.vstack((np.c_[P,np.zeros((len(P),k))],np.c_[Z,-np.eye(k)],np.c_[-Z,-np.eye(k)]))
    res=linprog(np.r_[np.zeros(n),np.ones(m),np.full(k,eps)],A_ub=mat,b_ub=np.r_[-H,np.zeros(len(mat)-len(H))],bounds=([(-4,4)]*55+[(0,0)])*m+[(None,None)]*m+[(0,None)]*k)
    if not res.success: raise ValueError(res.message)
    w=res.x[:n].reshape(m,56)
    costs=np.array([100*(Y@v).max() for Y,v in zip(Ys,w)])
    print('components',costs,'total',sum(costs),'norm',np.abs(w@diff.T).sum(axis=1),flush=True)
    return w,costs
def find(theta=16,eps=.0001):
    n=64
    G=np.array([(i,j,k) for i,j,k in comb(range(theta+1),3) if k<=i+j])
    p=np.arange(1,6)/100
    F=stats(table(G/n,[p,p,p],n=64))
    H=np.maximum(pass0,act)
    t,r=grouped()
    w,c=obtain([F[G[:,2]>=8]],B,H,eps)
    z,e=obtain([F[G[:,2]<=8],F[G[:,0]<=8]],r,H[t],eps)
    lines=[]
    for a,b in [(w,c),(z,e)]:
        for v,target in zip(a,b):
            row=np.ceil(6000*v-1e-7).astype(int)
            lines.append([*row,0,int(6000*(target+(4.999-sum(b))/len(b)))])
    Path('prices.txt').write_text('3\n'+''.join(' '.join(map(str,row))+'\n' for row in lines),encoding='utf8')
if __name__=='__main__':find()


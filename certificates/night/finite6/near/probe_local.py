"""Floating diagnostics for uniformly large correlations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from design import *

def grid(N=128,cap=32):
    G=np.array([v for v in comb(range(cap+1),3) if v[2]<=v[0]+v[1]])
    T=np.vstack([tagged(table(g/N,[p]*3,n=52),3) for g in np.array_split(G,len(G)//120+1)])
    return G,T/h

def solve(G,T,cap,groups=(5,),eps=.0001):
    V=[];y=[]
    for n in groups:
        B,_,_,Y=payoff(n,[2])
        V.append(B);y.append(Y.reshape(-1,len(B)).max(axis=0))
    V=np.vstack(V);y=np.concatenate(y)
    T=T[G[:,2]<=cap];g=G[G[:,2]<=cap]
    D=mixing(3)
    M=len(D)
    A=sp.bmat([[-sp.csr_matrix(V),sp.csr_matrix((len(V),1)),sp.csr_matrix((len(V),M))],
               [sp.csr_matrix(T),-np.ones((len(T),1)),None],
               [sp.csr_matrix(D),sp.csr_matrix((M,1)),-sp.eye(M)],
               [-sp.csr_matrix(D),None,-sp.eye(M)]],format='csr')
    sol=linprog(np.r_[np.zeros(84),1,np.full(M,eps)],A_ub=A,b_ub=np.r_[-y,np.zeros(A.shape[0]-len(y))],bounds=[(-4,4)]*83+[(0,0)]+[(0,None)]*(1+M),options={'threads':1})
    if not sol.success:raise ValueError(sol.message)
    C=np.ceil(sol.x[:84]*24000-1e-6).astype(int)
    scores=T@C/24000
    print(cap,groups,eps,round(scores.max(),5),'norm',round(abs(D@C).sum()/24000,2),'arg',g[scores.argmax()],flush=True)
    return C

if __name__=='__main__':
    G,T=grid()
    rows=Path('prices.txt').read_text().splitlines()
    for row,(n,cap,eps) in zip(rows,[(3,32,.0001),(4,32,.0001),(5,23,.00025)]):
        p=solve(G,T,cap,(n,),eps)
        print('matches candidate',np.array_equal(p,np.array(row.split()[4:],int)))

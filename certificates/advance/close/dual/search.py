"""Search for paired certificates. Candidate generator only."""
from pathlib import Path
from itertools import combinations_with_replacement as comb,product
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'one'))
from probe import np,table,linprog,sp
from fit import singles

pairs=list(comb(range(6),2))
marked=list(product(pairs,range(6)))
labels=list(product(range(6),repeat=3))
tag=np.eye(126)[[marked.index((tuple(sorted((a,b))),c)) for a,b,c in labels]]
def mixed(array):
    a=array.reshape(6,6,6,-1)
    for i in range(3):a=-np.diff(a,axis=i,append=0)
    return a.reshape(216,-1)

def payoff(rank,dual):
    rows=[]
    H=[]
    for a,b in product(pairs,repeat=2):
        for gate in [0,1]:
            x=np.zeros(264 if dual else 132)
            for i,(u,v) in enumerate(((a,b),(b,a))):
                for t in v:
                    x[marked.index((u,t))+(126*i if dual else 0)]+=.5 if dual else .25
                    x[252+6*(1-i)+t if dual else 126+t]+=gate*(.5 if dual else .25)
            rows.append(x)
            def f(k):
                r=max([0]+[i for i,v in enumerate(sorted(a+b+(k,)),1) if i>v])
                return sum(v<r for v in a+b)/max(r,1)
            H.append(max(f(k) for k in range(6) if (k>=rank)==gate))
    return np.array(rows),H

def source(n=32):
    g=np.array([(i,j,k)for i in range(5*n//32+1) for j,k in comb(range(n+1),2)if k<=i+j and i+j+k<=2*n and k>=5*n//32])
    p=np.arange(1,6)/100
    T=np.concatenate([table(t/n,[p,p,p],n=48).transpose(0,2,3,1).reshape(-1,216)for t in np.array_split(g,6)])
    seq=np.unique(np.r_[np.arange(0,100001,1000),np.arange(100000,900001,10000),np.arange(900000,1000001,1000)])
    V=singles(128,p,seq[1:-1]/10**6)
    return g*(32/n),100*T@tag,seq,V


def solve(data,a,b,l,h,eps=.0008,rank=3):
    dual=a==0 and b==5
    size=2 if dual else 1
    X,H=payoff(rank,dual)
    g,Y,c,V=data
    u,v,w=g.T
    Q=V[:,(c>=l)&(c<=h)].reshape(-1,6)*100
    pools=[Y[u<=2],Y[u>=2],Q,Q] if dual else [Y[(u>=a)&(u<=b)],Q]
    regular=np.kron(np.eye(size),mixed(tag))
    width=132*size
    count=2*size
    m=len(regular)
    cost=np.r_[np.zeros(width),np.ones(count),np.full(m,eps)]
    bounds=([(-3,3)]*125+[(0,0)])*size+[(-3,3)]*(6*size)+[(None,None)]*count+[(0,None)]*m
    selected=[set(np.linspace(0,len(y)-1,30,dtype=int))for y in pools]
    reg=sp.csr_matrix(np.c_[regular,np.zeros((m,6*size))])
    base=sp.bmat([[-sp.csr_matrix(X),sp.csr_matrix((len(X),count)),sp.csr_matrix((len(X),m))],
                  [reg,sp.csr_matrix((m,count)),-sp.eye(m)],
                  [-reg,sp.csr_matrix((m,count)),-sp.eye(m)]])
    offsets=np.cumsum([0]+[y.shape[1]for y in pools])
    for _ in range(100):
        vec=[y[list(sorted(S))]for y,S in zip(pools,selected)]
        rows=sp.hstack((sp.block_diag(vec),-sp.csr_matrix(np.repeat(np.eye(count),list(map(len,vec)),axis=0)),sp.csr_matrix((sum(map(len,vec)),m))))
        A=sp.vstack((base,rows))
        sol=linprog(cost,A_ub=A,b_ub=np.r_[-np.array(H),np.zeros(A.shape[0]-len(H))],bounds=bounds)
        if not sol.success:raise ValueError(sol.message)
        good=True
        for j,(y,S,t) in enumerate(zip(pools,selected,offsets)):
            z=y@sol.x[t:t+y.shape[1]]-sol.x[width+j]
            if z.max()>1e-6:
                S.update(np.argsort(z)[-20:]);good=False
        if good:break
    coeff=np.ceil(24000*sol.x[:width]-1e-6).astype(int)
    vals=[coeff[i:j]for i,j in zip(offsets[:-1],offsets[1:])]
    scores=np.array([(y@x).max()for y,x in zip(pools,vals)])
    gap=120000-scores.sum()
    print(a,b,l,h,rank,round(scores.sum()/24000,5),round(gap,2),np.round(np.abs(regular@coeff[:126*size]).reshape(size,216).sum(1)/24000,2),np.rint(scores).astype(int),flush=True)
    goals=np.floor(scores+gap*np.array([.43,.43,.06,.06] if dual else [.88,.10])).astype(int)
    return [[*vals[i],0,goals[i]]for i in range(size)]+[[l,h,*vals[i],0,0,goals[i]]for i in range(size,count)]
def main():
    data=source()
    marked_rows=[]
    gate_rows=[]
    for a,b in [(0,2),(2,5),(0,5)]:
        for l,h in [(0,30000),(30000,1000000)]:
            rows=solve(data,a,b,l,h)
            marked_rows+=rows[:len(rows)//2]
            gate_rows+=rows[len(rows)//2:]
    for path,rows in [('prices.txt',marked_rows),('gates.txt',gate_rows)]:
        Path(path).write_text('8\n'+''.join(' '.join(map(str,row))+'\n' for row in rows),encoding='utf8')
if __name__=='__main__':main()

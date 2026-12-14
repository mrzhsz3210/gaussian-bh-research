"""Floating-point candidate search, using labelled pairs and two alternative thresholds."""
from itertools import combinations_with_replacement as comb, product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'one'))
from probe import np,sp,linprog,allowed,table
from fit import singles
from scipy.linalg import block_diag

pairs=list(comb(range(6),2))
tag=[x+(t,) for x in pairs for t in range(6)]
index=[tag.index((min(x,y),max(x,y),z)) for x,y,z in product(range(6),repeat=3)]
axis=np.eye(126)[index].reshape(6,6,6,-1)
for k in range(3):axis=-np.diff(axis,axis=k,append=0)
mix=np.unique(axis.reshape(216,-1),axis=0)
penalty=block_diag(mix,mix)
scale=48000

def base():
    rows=[]
    loss=[]
    for x,y in product(pairs,repeat=2):
        for gate in (0,1,2):
            v=np.zeros(270)
            for t in y:
                v[tag.index(x+(t,))]+=.5
                v[264+t]+=int(gate>=1)*.5
            for t in x:
                v[126+tag.index(y+(t,))]+=.5
                v[252+t]+=int(gate>=1)*.5
                v[258+t]+=int(gate>=2)*.5
            rows.append(v)
            def f(k):
                r=max([0]+[i for i,b in enumerate(sorted(x+y+(k,)),1) if b<i])
                return sum(b<r for b in x+y)/max(r,1)
            loss.append(max(f(k) for k in range(6) if (k>=2)+(k>=3)==gate))
    return np.array(rows),loss

def optimize(pools,l,h,a,b,eps=.00014):
    X,w=base()
    d=len(penalty)
    offsets=[0,126,252,258,264]
    cost=np.r_[np.zeros(270),np.ones(5),np.full(d,eps)]
    R=sp.csr_matrix(np.c_[penalty,np.zeros((d,23))])
    C=sp.hstack([-sp.csr_matrix(X),sp.csr_matrix((len(X),5+d))])
    E=sp.bmat([[R,-sp.eye(d)],[-R,-sp.eye(d)]])
    keep=[set(np.linspace(0,len(Y)-1,60,dtype=int)) for Y in pools]
    for _ in range(50):
        V=[Y[sorted(s)]for Y,s in zip(pools,keep)]
        W=-np.repeat(np.eye(5),list(map(len,V)),axis=0)
        D=sp.hstack([sp.block_diag(V),W,sp.csr_matrix((len(W),d))])
        Z=sp.vstack([C,D,E],format='csr')
        sol=linprog(cost,A_ub=Z,b_ub=np.r_[-np.array(w),np.zeros(Z.shape[0]-len(w))],
            bounds=([(-3,3)]*125+[(0,0)])*2+[(-3,3)]*18+[(None,None)]*5+[(0,None)]*d)
        if not sol.success:raise ValueError(sol.message)
        ok=True
        for j,(Y,s,u) in enumerate(zip(pools,keep,offsets)):
            v=Y@sol.x[u:u+Y.shape[1]]-sol.x[270+j]
            if v.max()>1e-6:
                s.update(np.argsort(v)[-20:])
                ok=False
        if ok:break
    c=np.ceil(sol.x[:270]*scale-1e-7).astype(np.int64)
    y=np.split(c,offsets[1:])
    z=np.array([(f@v).max() for f,v in zip(pools,y)])
    slack=5.01*scale-z.sum()
    print(l,h,a,b,'score',round(z.sum()/scale,6),'gap',round(slack),'targets',np.round(z,1),'mix',*(int(abs(mix@u).sum()) for u in y[:2]),flush=True)
    t=np.floor(z+slack*np.array([.43,.45,.035,.035,.035])).astype(np.int64)
    return [[*y[0],0,t[0]],[*y[1],0,t[1]],[l,h,*y[2],0,0,t[2]],[a,b,*y[3],0,0,t[3]],[l,h,*y[4],0,0,t[4]]]

def labeled(T):
    return np.array([T[:,z,x,y]+(T[:,z,y,x] if x!=y else 0) for x,y,z in tag]).T
def region():
    p=np.arange(1,6)/100
    def T(G):return 100*np.concatenate([table(t,[p,p,p],n=56) for t in np.array_split(G,5)])
    g=np.array([(i,j,k) for i in range(9) for j in range(12,129,2) for k in range(j,j+i+1) if i+j+k<=256])
    A=labeled(T(g/128))
    g=allowed(32)
    g=g[g[:,0]>=3]
    F=T(g/32)
    B=np.vstack([labeled(F.transpose(0,j+1,(j+1)%3+1,(j+2)%3+1))[g[:,j]>=5] for j in range(3)])
    c=np.unique(np.r_[np.arange(0,100001,500),np.arange(100000,200001,2500),np.arange(200000,1000001,10000)])
    V=100*singles(128,p,c[1:-1]/10**6)
    def W(l,h):return V[:,(c>=l)&(c<=h)].reshape(-1,6)
    return A,B,W

ranges=[(l,h,a,b) for l,h in [(47000,55000),(55000,10**6)] for a,b in [(17000,19500),(19500,20500),(20500,22500)]]
ranges+=[(47000,10**6,0,17000),(47000,10**6,22500,10**6),
        (0,25000,0,25000),(25000,35000,0,35000),(35000,42000,0,42000),(42000,47000,0,47000)]
if __name__=='__main__':
    A,B,W=region()
    rows=[optimize([A,B,W(l,h),W(a,b),W(l,h)],l,h,a,b) for l,h,a,b in ranges]
    for name,array in zip(['first','second','x2','x3','y2'],zip(*rows)):
        Path(name+'.txt').write_text(str(len(array))+'\n'+''.join(' '.join(map(str,x))+'\n' for x in array),encoding='utf8')



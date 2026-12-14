"""Refit prices on a sample of feasible angles. This is never a proof."""
from pathlib import Path
import sys, json, math
from itertools import product,combinations,combinations_with_replacement as comb
from functools import lru_cache
import numpy as np
from scipy.special import ndtr,ndtri,roots_legendre
from scipy import sparse as sp
from scipy.optimize._highspy import _core as hp

ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from proof import discrete
from interp import charges,floor5

# Floating quadrature and symmetric incidence matrices adapted from
# bh4/advance/one/probe.py in this project.
def table(angles,ps,n=28):
    # Three-way bin laws from a path of Gaussian correlation matrices.
    roots,weights=roots_legendre(n)
    knots=(1+roots)*.5
    r=np.cos(np.pi*angles)
    p=[np.r_[v,1.] for v in ps]
    z=[ndtri(v) for v in ps]
    T=np.einsum('i,j,k->ijk',*p)
    T=np.broadcast_to(T,(len(r),*T.shape)).copy()
    for k,(i,j) in enumerate(((1,2),(2,0),(0,1))):
        J=T.transpose(0,1+i,1+j,1+k)
        x,y=z[i][:,None],z[j][None,:]
        x1,x2=(x+y)**2/4,(x-y)**2/4
        for a,w in zip(knots,weights):
            t,s,u=(r[:,[k,j,i]]*(1-a*a)).T[:,:,None,None]
            p1=1+t
            p2=1-t
            den=(w*a*r[:,k,None,None]/(2*np.pi))*np.exp(-x1/p1-x2/p2)/np.sqrt(p1*p2)
            m=(s+u)/(2*p1)*(x+y)+(s-u)/(2*p2)*(x-y)
            std=np.sqrt((1-(s+u)**2/(2*p1)-(s-u)**2/(2*p2)).clip(min=1e-15))
            J[:,:-1,:-1,-1]+=den
            J[:,:-1,:-1,:-1]+=den[:,:,:,None]*ndtr((z[k]-m[:,:,:,None])/std[:,:,:,None])
    for ax in range(1,4):T=np.diff(T,axis=ax,prepend=0.)
    return T

def stats(T,d=3):
    idx=np.asarray(list(comb(range(6),d)))
    out=np.zeros((len(T),len(idx)))
    for x in np.ndindex(*(6,)*d):
        pos=np.where((idx==sorted(x)).all(axis=1))[0][0]
        out[:,pos]+=T[(slice(None),*x)]
    return out

def vectors(size):
    bins=np.array(list(comb(range(6),4)))
    idx=np.array(list(comb(range(6),size)))
    A=np.zeros((len(bins),len(idx)))
    from itertools import combinations
    for i in combinations(range(4),size):
        A+=(bins[:,None,list(i)]==idx[None]).all(axis=2)
    A/=A.sum(axis=1)[:,None]
    return bins,A
bins,B=vectors(3)
_,C=vectors(2)
pass0=np.any(bins<np.arange(1,5),axis=1)
j=np.max((bins<np.arange(2,6))*np.arange(1,5),axis=1)
act=j/(j+1)
off=np.maximum(pass0,np.where(j>=2,act,0))
def allowed(n):
    return np.array([u for u in comb(range(n+1),3) if 2*u[2]<=sum(u)<=2*n])

pair=list(comb(range(6),2))
tri=list(comb(range(6),3))
def mixed(T):
    n=T.shape[0]
    d=T.shape[3]
    return np.stack([(T[:,a,b]+(T[:,b,a] if a!=b else 0)) for a,b in pair],axis=1).reshape(n,21*d)

class Data:
    def __init__(self,q,n,gate,grid):
        self.n=n
        self.q=q
        self.h=q/5
        p=self.h*np.arange(1,6)
        self.y=np.array(gate)
        self.g=grid
        self.G=self.g/n
        T=np.concatenate([table(t/n,[p,p,p],n=36) for t in np.array_split(self.g,max(1,len(self.g)//400))])/self.h
        self.T=stats(T)
        self.H=np.vstack([self.G[:,[k,(k+1)%3,(k+2)%3]] for k in range(3)])
        self.tag=np.vstack([mixed(T.transpose(0,(k+1)%3+1,(k+2)%3+1,k+1)) for k in range(3)])
        if np.array_equal(self.y,p):
            self.gate=self.tag
        else:
            self.gate=np.vstack([mixed(table(t[:,[2,1,0]],[p,p,self.y],n=34)) for t in np.array_split(self.H,max(1,len(self.H)//220))])/self.h
        self.d=len(self.y)+1

@lru_cache(None)
def basis(d):
    return np.vstack([np.c_[B,np.kron(C,e[None,:])] for e in np.eye(d)])

@lru_cache(None)
def match_basis(d):
    x=np.array(list(product(range(21),range(21),range(d))))
    N=len(x)
    ia,ib,iu=x.T
    p=np.asarray(pair)
    rows=np.arange(N)
    G=np.zeros((N,2*126+2*21*d))
    act=np.zeros((N,6))
    for a,b,t in [(ia,ib,0),(ib,ia,1)]:
        for j in range(2):
            G[rows,126*t+a*6+p[b,j]]+=.5
        G[rows,252+21*d*t+a*d+iu]=1
    truth=np.c_[p[ia],p[ib]]
    for k in range(6):
        v=np.sort(np.c_[truth,np.full(N,k)],axis=1)
        r=np.max(np.arange(1,6)*(v<np.arange(1,6)),axis=1)
        act[:,k]=(truth<r[:,None]).sum(axis=1)/np.maximum(1,r)
    return G,act,iu

def fast(X,loss,pools,limit,penalty,eps):
    sizes=[Y.shape[1] for Y in pools]
    offsets=np.cumsum([0]+sizes)
    total=offsets[-1]; m=len(pools)
    H=hp._Highs()
    H.setOptionValue('threads',1)
    H.setOptionValue('output_flag',False)
    H.setOptionValue('primal_feasibility_tolerance',1e-6)
    H.setOptionValue('dual_feasibility_tolerance',1e-6)
    H.setOptionValue('solver','ipm')
    H.setOptionValue('presolve','off')
    H.setOptionValue('run_crossover','off')
    H.setOptionValue('ipm_optimality_tolerance',1e-9)
    z=penalty.shape[0]
    cost=np.r_[np.zeros(total),np.ones(m),np.full(z,eps)]
    LB=np.r_[np.full(total,-limit),np.full(m,-1e30),np.zeros(z)]
    UB=np.r_[np.full(total,limit),np.full(m+z,1e30)]
    LB[offsets[1:]-1]=UB[offsets[1:]-1]=0
    H.addCols(len(cost),cost,LB,UB,0,[],[],[])
    def add(C,val):
        spm=sp.csr_matrix(C)
        H.addRows(spm.shape[0],np.full(spm.shape[0],-1e30),val,spm.nnz,spm.indptr,spm.indices,spm.data)
    C=sp.hstack((-sp.csr_matrix(X),sp.csr_matrix((len(loss),m+z))))
    add(C,-loss)
    if z:
        for sign in (1,-1):
            add(sp.hstack((penalty*sign,sp.csr_matrix((z,m)),-sp.eye(z))),np.zeros(z))
    addrows=[set(np.linspace(0,len(Y)-1,min(60,len(Y)),dtype=int)) for Y in pools]
    used=[set()for y in pools]
    for it in range(30):
        for i,s in enumerate(addrows):
            if not s:continue
            used[i]|=s
            Xp=pools[i][sorted(s)]
            arr=sp.hstack([sp.csr_matrix((len(s),offsets[i])),sp.csr_matrix(Xp),sp.csr_matrix((len(s),total-offsets[i+1]+i)),-np.ones((len(s),1)),sp.csr_matrix((len(s),m+z-i-1))])
            add(arr,np.zeros(len(s)))
        H.run()
        stat=H.getModelStatus()
        if stat!=hp.HighsModelStatus.kOptimal and not H.getSolution().value_valid:
            return 10,None
        x=np.array(H.getSolution().col_value)
        addrows=[]
        values=[]
        for i,y in enumerate(pools):
            v=y@x[offsets[i]:offsets[i+1]]
            values.append(v.max())
            bad=np.flatnonzero(v>x[total+i]+.0003)
            addrows.append(set(bad[v[bad].argsort()[-20:]])-used[i])
        if not any(addrows):break
    return sum(values),x[:total]

@lru_cache(None)
def reg(d,kind):
    if kind=='sym':
        n=56
        ids=[tri.index(tuple(sorted(x))) for x in product(range(6),repeat=3)]
    else:
        n=21*d
        ids=[pair.index(tuple(sorted((i,j))))*d+k for i,j,k in product(range(6),range(6),range(d))]
    A=np.eye(n)[ids].reshape(6,6,d,n)
    for i in range(3):A=-np.diff(A,axis=i,append=0)
    return sp.csr_matrix(np.unique(A.reshape(-1,n),axis=0))

def compress(D,idx):
    d=D.d
    idx=sorted(set(idx))
    z=D.gate.reshape(-1,21,d)
    z=np.stack([z[:,:,i:j].sum(axis=2) for i,j in zip([0]+idx,idx+[d])],axis=2).reshape(len(z),-1)
    return z

def gates(D,edges):
    # edges: (rank, index of lower knot, index of upper knot)
    idx=sorted({i for t,l,r in edges for i in [l,r] if 0<i<D.d})
    z=compress(D,idx)
    d=len(idx)+1
    allowed=np.ones((d,6),dtype=bool)
    for t,l,r in edges:
        for j,(a,b) in enumerate(zip([0]+idx,idx+[D.d])):
            if b<=l:allowed[j,:t]=False
            if a>=r:allowed[j,t:]=False
    assert allowed.any(axis=1).all()
    return z,allowed

S=24000
DEN=10**7
UNIT=10**6

def build(D,kind,edges,cut):
    m=cut/32
    z,admit=gates(D,edges)
    d=len(admit)
    a,b,c=D.H.T
    if kind=='U':
        X=basis(d)
        f=np.stack([np.where(j>=k,act,pass0)for k in range(6)],axis=1)
        loss=np.vstack([f[:,v].max(axis=1)for v in admit]).ravel()
        pools=[D.T[D.G[:,0]>=m],z[a>=m]]
        R=[reg(6,'sym'),reg(d,'tag')]
    else:
        X,f,u=match_basis(d)
        loss=np.where(admit[u],f,0).max(axis=1)
        T=D.tag[a<=m];Z=z[a<=m]
        if kind=='M':
            X=np.c_[(X[:,:126]+X[:,126:252])*.5,(X[:,252:252+21*d]+X[:,252+21*d:])*.5]
            pools=[T,Z]; R=[reg(6,'tag'),reg(d,'tag')]
        else:
            pools=[T,D.tag[a>=m],Z,z[a>=m]]
            R=[reg(6,'tag'),reg(6,'tag'),reg(d,'tag'),reg(d,'tag')]
    return X,loss,pools,sp.block_diag(R)

def to_tag(v):
    if len(v)!=56:return v
    return np.array([v[tri.index(tuple(sorted(pair[k]+(j,))))]for k in range(21) for j in range(6)])

def create(data,kind,edges,cut,eps):
    X,loss,pools,P=build(data[0],kind,edges,cut)
    for D in data[1:]:
        mats=build(D,kind,edges,cut)[2]
        pools=[np.vstack([a,b])for a,b in zip(pools,mats)]
    _,prices=fast(X,loss,pools,limit=3,penalty=P,eps=eps)
    assert prices is not None
    c=np.ceil(prices*S-1e-6).astype(np.int64)
    assert abs(c).max()<=4*S
    steps=np.cumsum([v.shape[1]for v in pools])[:-1]
    shortfall=max(0,-np.min(X@c-loss*S))
    if shortfall>1e-6:
        c[:steps[0]]+=math.ceil(shortfall)
    assert np.min(X@c-loss*S)>-1e-6
    C=np.split(c,steps)
    return {'mode':kind,'edges':edges,'coeff':[to_tag(u).tolist()for u in C]}

@lru_cache(maxsize=2)
def datafit(q,k,cut):
    shade=allowed(32)
    shade=shade[(2*shade[:,2]==shade.sum(1))|(shade.sum(1)==64)|((cut%2==1)&np.any(shade==cut,axis=1))]
    g=np.unique(np.vstack([3*shade,6*allowed(16)]),axis=0)
    return Data(q/UNIT,96,gate=np.array(k[1:-1])/DEN,grid=g)
def pick(D,c,cut):
    z,_=gates(D,c['edges'])
    t=cut/32
    a=D.H[:,0]
    kind=c['mode']
    v=c['coeff']
    if kind=='U':
        score=D.T[D.G[:,0]>=t]@[v[0][pair.index((i,k))*6+j]for i,j,k in tri]
        return [math.ceil(score.max()),math.ceil((z[a>=t]@v[1]).max())]
    use=[a<=t]
    if kind=='P':use.append(a>=t)
    return [math.ceil((pool[w]@x).max())for pool,w,x in zip([D.tag]*len(use)+[z]*len(use),use*2,v)]

def weights(kind):
    return {'M':[.48,.51],'U':[.62,.37],'P':[.24,.36,.21,.18]}[kind]


def search(left,right,selected=None):
    template=ROOT/'cert'/f'band{left}_{right}.json'
    data=json.loads(template.read_text())
    # The reference file supplies the partition only. No stored price enters the LP.
    partition=[(r['mode'],r['edges']) for r in data.pop('rows')]
    data['rows']=[]
    cut=data['cut']
    D=[datafit(q,tuple(k),cut) for q,k in zip(data['q'],data['knots'])]
    lower=[float(x)for x in floor5(data)]
    for index,(kind,edges) in enumerate(partition):
        if selected is not None and index!=selected:continue
        eps={'U':.0012 if cut==4 else .00065,'M':.00055,'P':.0005}[kind]
        row=create(D,kind,edges,cut=cut,eps=eps)
        states=discrete(data,row)
        error=float(sum(charges(data,row)))
        estimates=[pick(t,row,cut)for t in D]
        budget=[math.floor(S*b-error*5*UNIT/q)-sum(v)-3 for q,b,v in zip(data['q'],lower,estimates)]
        row['goals']=[[a+math.floor(w*g)for a,w in zip(v,weights(kind))]for v,g in zip(estimates,budget)]
        print(index,kind,edges,'states',states,'sample budgets',budget,flush=True)
        data['rows'].append(row)
    if not data['rows']:raise ValueError('empty selection')
    suffix='' if selected is None else f'_row{selected}'
    target=Path(__file__).parent/f'trial_{left}_{right}{suffix}.json'
    target.write_text(json.dumps(data,separators=(',',':')))
    print('Unverified candidate',target)
if __name__=='__main__':
    search(*map(int,sys.argv[1:]))



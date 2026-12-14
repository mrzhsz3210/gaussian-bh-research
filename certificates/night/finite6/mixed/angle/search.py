"""Floating-point proposal only. Writes candidate.txt and leaves the proof inputs unchanged."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from design import *
from cases import model

def states(case,groups):
    parts=[(5,),(2,3),(2,2,1),(2,3),(1,4)][case]
    X=np.array([sum(xs,()) for xs in product(*(comb(range(7),n) for n in parts))
                if case!=2 or xs[0]<=xs[1]])
    codes=np.array(list(comb(range(7),3)))@[1,7,49]
    order=np.argsort(codes)
    scores=[]
    for group in groups:
        slots=np.array([np.sort(X[:,t])@[1,7,49] for t in group])
        scores.append(np.eye(84)[order[np.searchsorted(codes[order],slots)]].mean(0))
    values=[]
    for alt in range(7):
        z=np.sort(np.column_stack((X,np.full(len(X),alt))))
        r=((z<np.arange(1,7))*np.arange(1,7)).max(1)
        values.append((X<r[:,None]).sum(1)/np.maximum(r,1))
    return np.hstack(scores),np.maximum.reduce(values)

def propose(G,T,case,eps=.00015,cap=1.5):
    _,groups,boxes=model(case)
    X,Y=states(case,groups)
    k=len(groups)
    ticks=np.arange(11)
    transfer=np.zeros((k,len(ticks)))
    if case==1:transfer[:,3:9]=np.array([1,-3,3])[:,None]/3
    if case==2:
        transfer[:,:2]=np.array([0,-1,1])[:,None]
        transfer[:,3:9]=np.array([1,-1,-.5])[:,None]
    mask=[((G>=np.array(a)*2)&(G<=np.array(b)*2)).all(1) for a,b in boxes]
    E=index(G,2*ticks).mean(1)
    reg=sp.block_diag([mixing(3)]*k,format='csr')
    m=reg.shape[0];d=len(ticks)
    bounds=([(-3,3)]*83+[(0,0)])*k+[(-cap,cap)]*d+[(None,None)]*k+[(0,None)]*m
    adjust=np.vstack([E[s]*a for s,a in zip(mask,transfer)])
    target=np.repeat(np.eye(k),[s.sum() for s in mask],axis=0)
    data=sp.block_diag([T[s] for s in mask],format='csr')
    M=sp.bmat([[-sp.csr_matrix(X),sp.csr_matrix((len(X),d)),sp.csr_matrix((len(X),k)),sp.csr_matrix((len(X),m))],
               [data,-sp.csr_matrix(adjust),-target,None],[reg,None,None,-sp.eye(m)],[-reg,None,None,-sp.eye(m)]],format='csr')
    cost=np.r_[np.zeros(84*k+d),np.ones(k),np.full(m,eps)]
    sol=linprog(cost,A_ub=M,b_ub=np.r_[-Y,np.zeros(M.shape[0]-len(Y))],bounds=bounds,options={'threads':1})
    if not sol.success:raise ValueError(sol.message)
    c=np.ceil(sol.x[:84*k]*24000-1e-5).astype(int).reshape(k,84)
    p=np.rint(transfer*np.rint(sol.x[84*k:84*k+d]*4000)*6).astype(int)
    values=[T[s]@a-E[s]@b for a,b,s in zip(c,p,mask)]
    top=np.ceil([v.max() for v in values]).astype(int)
    target=143890
    gap=target-top.sum()
    print('case',case,'bound',round(top.sum()/24000,6),'parts',top,'norm',round(np.abs(reg@c.ravel()).sum()/24000,2),'gap',gap,flush=True)
    extra=np.full(k,gap//k)
    extra[-1]+=gap-extra.sum()
    return np.c_[c,p,np.zeros((k,33-d),int),top+extra]

if __name__=='__main__':
    G=np.array([g for g in comb(range(21),3) if g[2]<=g[0]+g[1]])
    T=np.vstack([tagged(table(g/64,[p]*3,n=54),3) for g in np.array_split(G,len(G)//120+1)])/h
    rows=np.vstack([propose(G,T,i) for i in range(5)])
    np.savetxt('candidate.txt',rows,fmt='%d')
    if Path('prices.txt').exists():print('matches',Path('prices.txt').read_text()==Path('candidate.txt').read_text())

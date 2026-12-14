"""Generate candidates only. All coefficients are verified separately."""
from itertools import combinations,combinations_with_replacement as comb,product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'one'))
from probe import np,sp,linprog,allowed,table,stats
from fit import singles
from scipy.linalg import block_diag

tri=list(comb(range(6),3))
axis=np.eye(56)[[tri.index(tuple(sorted(x))) for x in product(range(6),repeat=3)]].reshape(6,6,6,56)
for a in range(3):axis=-np.diff(axis,axis=a,append=0)
penalty=block_diag(*[axis.reshape(216,56)]*2)
penalty=np.unique(penalty,axis=0)
scale=48000

def base(star):
    rows=[]
    loss=[]
    pairs=list(comb(range(6),2))
    for x,y in (product(tri,comb(range(6),1)) if star else product(pairs,repeat=2)):
        for gate in (0,1):
            v=np.zeros(124)
            if star:
                v[tri.index(x)]=1
                for ij in combinations(x,2):v[56+tri.index(tuple(sorted(ij+y)))]+=1/3
                for t in x:v[112+t]+=gate/3
                v[118+y[0]]=gate
            else:
                for t in y:
                    v[tri.index(tuple(sorted(x+(t,))))]+=.5
                    v[118+t]+=gate*.5
                for t in x:
                    v[56+tri.index(tuple(sorted(y+(t,))))]+=.5
                    v[112+t]+=gate*.5
            rows.append(v)
            def f(k):
                r=max([0]+[i for i,b in enumerate(sorted(x+y+(k,)),1) if b<i])
                return sum(b<r for b in x+y)/max(r,1)
            loss.append(max(f(k) for k in range(6) if (k>=2)==gate))
    return np.array(rows),loss

def optimize(pools,l,h,k,eps=.00010):
    X,w=base(k=="D")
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
    t=np.floor(z+slack*np.array([.43,.47,.044,.044])).astype(np.int64)
    return [[*y[0],0,t[0]],[*y[1],0,t[1]],[l,h,*y[2],0,0,t[2]],[l,h,*y[3],0,0,t[3]]]

def main():
    n=32
    g=allowed(n)
    g=g[g[:,0]>=2]
    p=np.arange(1,6)/100
    Y=100*np.concatenate([stats(table(t/n,[p,p,p],n=48)) for t in np.array_split(g,5)])
    c=np.unique(np.r_[np.arange(0,100001,500),np.arange(100000,200001,2500),np.arange(200000,1000001,10000)])
    V=100*singles(128,p,c[1:-1]/10**6)
    cuts=[0,25000,35000,40500,45500,51500,65000,100000,1000000]
    a,b,d=g.T
    cat={'A':[(a>=2)&(a<=4)&(b>=5),a>=5],
         'B':[(a>=4)&(a<=7)&(b>=7),a>=7],
         'C':[(a>=4)&(a<=7)]*2,
         'D':[a>=7,(a>=4)&(a<=7)&(d>=7)]}
    for k,(r,s) in cat.items():
        print(k,flush=True)
        rows=[]
        for l,h in zip(cuts,cuts[1:]):
            G=V[:,(c>=l)&(c<=h)].reshape(-1,6)
            rows.append(optimize([Y[r],Y[s],G,G],l,h,k))
        for name,array in zip(['first','second','left','right'],zip(*rows)):
            Path(name+str(k)+'.txt').write_text(str(len(array))+'\n'+''.join(' '.join(map(str,x))+'\n' for x in array),encoding='utf8')
if __name__=='__main__':main()

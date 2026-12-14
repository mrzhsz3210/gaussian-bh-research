"""Exact certificate for two separated pairs in six tests. Run from this directory."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from pathlib import Path
import sys
import numpy as np
from flint import arb,ctx

assert __debug__
duo=Path(__file__).resolve().parent.parent/'duo'
sys.path.insert(0,str(duo))
from verify import tables,M,P,J
from lower import compare

S=10**6
T=2**23
N=2**14
R=512
H=77
pairs=list(combinations_with_replacement(range(7),2))
def load():
    seen=np.zeros((H,H,R),dtype=bool)
    rows=[]
    for line in Path('prices.txt').read_text().splitlines():
        q=list(map(int,line.split()))
        assert len(q)==91 and max(map(abs,q))<101*S and 0<=q[-1]<=S
        a,b,c,d,e,f=q[:6]
        assert 0<=a<b<=H and 0<=c<d<=H and 0<=e<f<=R
        seen[a:b,c:d,e:f]=True
        rows.append((q[:6],np.array(q[6:-1],dtype=np.int64).reshape(3,28),q[-1]))
    assert (seen|seen.swapaxes(0,1)).all()
    print('PASS boxes',len(rows),'cover',seen.size,'cells')
    return rows

def discrete():
    g=(60,60,30,30,0,0,0)
    h=(-10,-10,10,0,0,0,0)
    def index(i,j):return pairs.index(tuple(sorted((i,j))))
    w=[]
    for u,v,z in product(pairs,repeat=3):
        t=u+v
        k=max([0]+[n for n,b in enumerate(sorted(t+z),1) if b<n])
        f=60*sum(b<k for b in t)//max(1,k)
        x=4*f-2*sum(g[b] for b in t)
        y=2*sum(h[b] for b in t)*sum(b<3 for b in z)
        w.append([pairs.index(u),pairs.index(v),*(index(i,j) for i in u for j in v),x,y])
    return np.array(w,dtype=np.int64).T

def inputs():
    ctx.prec=96
    assert M==2**18 and P==2**29 and J==M*P and M%N==N%R==J%T==0
    z=[(arb(i)/60-1).erfinv()*arb(2).sqrt() for i in range(1,7)]
    for i,j in combinations_with_replacement(range(6),2):
        assert (z[i]+z[j])**2/4>arb(1)/625
        if i!=j:assert (z[i]-z[j])**2/4>arb(1)/625
    gap=120*(Q(80,8*N*N)+Q(43750,24*M*M)+Q(1,P))+Q(1,T)
    assert gap<Q(1,10**5)
    data=tables()
    vals=np.array([v[::M//N]//(J//T) for v in data.values()])
    assert abs(vals).max()<7*T
    return list(data),vals

def gatebounds():
    lines=(duo/'gates.txt').read_text(encoding='utf-8-sig').strip().splitlines()
    assert lines[-42]=='PASS intervals 4850 M 8192 N 4096'
    gates=[2000000]*4
    for s in lines[-41:]:
        i,y=map(int,s.split())
        assert i==len(gates) and 0<=y<=gates[-1]
        gates.append(y)
    return gates
def expectations(v,tab):
    keys,vals=tab
    mat=np.zeros((7,7),dtype=np.int64)
    for (i,j),x in zip(pairs,v):mat[i,j]=mat[j,i]=x
    op=np.diff(np.diff(mat,axis=0),axis=1)
    h=np.array([int(op[i,j])*(1 if i==j else 2) for i,j in keys],dtype=np.int64)
    t=int(abs(h).sum())
    u=120*int(mat[6,6])+2*sum((i+1)*int(mat[i,6]-mat[i+1,6]) for i in range(6))
    assert (abs(u)+7*t)*T<2**61
    return h@vals+u*T+-(-t*T//100000)

def run():
    rows=load()
    gates=gatebounds()
    i,j,s,t,u,v,x,y=discrete()
    for _,(A,B,F),r in rows:
        assert np.all(4*(A[i]+B[j])+F[s]+F[t]+F[u]+F[v]+r*y>=S*x)
    print('PASS discrete per row',len(i),'total',len(i)*len(rows),flush=True)
    tab=inputs()
    print('PASS angular interpolants',len(tab[0]),'grids',N,'midpoints',M,flush=True)
    bidx=np.minimum(44,np.maximum(0,np.arange(N+1)-1)//(N//64))
    peak=-2**62
    for n,((a,b,c,d,e,f),w,r) in enumerate(rows,1):
        A,B,F=[expectations(z,tab) for z in w]
        extra=np.array([-(-20*r*y*T//S) for y in gates],dtype=np.int64)
        F=F+extra[bidx]
        def upper(V,l,u):
            assert 0<=l<=u<=R
            return int(V[l*(N//R):u*(N//R)+1].max())
        z=4*(upper(A,a,b)+upper(B,c,d))+upper(F,e,f)
        z+=upper(F,max(e,a-f),min(R,b+f))
        z+=upper(F,max(e,c-f),min(R,d+f))
        z+=upper(F,max(e,a-d-f,c-b-f),min(R,b+d+f))
        peak=max(peak,z)
        print('row',n,'numerator',z)
    units=Q(peak,4*S*T)
    center=Q(1,20)+units/7200
    print('peak',units,'center',center,'display',float(center))
    compare(4,center)
    compare(5,Q(28853,576000))
    print('PASS')
if __name__=='__main__':run()


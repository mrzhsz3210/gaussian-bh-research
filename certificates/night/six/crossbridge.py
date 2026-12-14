"""Standalone exact audit using the full 6 by 6 alternative states."""
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from pathlib import Path
import math,json
import numpy as np

root=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Run without -O')
ratios={Q(i,j)for i,j in product(range(1,7),repeat=2)}
knots=sorted(t for t in ratios if t<=1)
W={(Q(1),)}
for _ in range(3):
    W={tuple(sorted((*w,x*f),reverse=True))for w in W for x in w for f in ratios|{0}if x*f<=1}
assert len(W)==3729
pts=set()
for w in W:
    d=math.lcm(*(x.denominator for x in w))
    for i in range(4):
        v=(w[i],)+w[:i]+w[i+1:]
        pts.add(tuple(int(t*d)for t in v))
W=np.array(sorted(pts),dtype=np.int64)
assert W.shape==(14301,4) and W.min()>=0 and W.max()<=1000
t=np.sort(np.reshape(W[:,:,None]*np.arange(1,7),(-1,24)),axis=1)
w=np.diff(t,axis=1,prepend=0)
U=np.array([int(u*60)for u in knots])
def basis(x,y,anti=False):
    if anti:return np.minimum(y*60,U[:-1]*x)-np.minimum(x*60,U[:-1]*y)
    return np.minimum(60*np.minimum(x,y),U*np.maximum(x,y))
def terms(edge,anti=False):
    return sum(basis(W[:,i,None],W[:,j,None],anti)for i,j in edge)
P=np.c_[60*W[:,1:].sum(1),60*W[:,0],terms(combinations([1,2,3],2)),terms([(0,i)for i in (1,2,3)]),terms([(0,i)for i in (1,2,3)],True)]
states=np.array(list(product(range(7,1,-1),repeat=2)))
def f(Y):
    r=np.zeros((len(Y),36),dtype=np.int64)
    for k in range(1,7):
        p=np.sum(Y<=k,axis=1)[:,None]
        r=np.where(p+np.sum(states<=k,axis=1)>=k,p*(60//k),r)
    return r
A=f(np.arange(1,8)[:,None])
B=np.array(list(product(range(1,8),repeat=4)))
v=f(B);h=A[B[:,0]-1];g=sum(A[B[:,i]-1]for i in [1,2,3])
tag=((t[:,:,None]-1)//np.maximum(W[:,None,:],1)).clip(0,6)
tag=np.where(W[:,None,:]==0,6,tag)
tag=tag@np.array([343,49,7,1])
def maximum(rate):
    dp=np.zeros((len(W),6,6),dtype=np.int64)
    for j in range(24):
        dp+=w[:,j,None,None]*rate[tag[:,j]].reshape(-1,6,6)
        np.maximum.accumulate(dp,axis=1,out=dp)
        np.maximum.accumulate(dp,axis=2,out=dp)
    return dp[:,-1,-1]

def check_bridge():
    data=json.loads((root/'../paths/bridge3.json').read_text(encoding='ascii'))
    assert len(data['plans'])==36 and len(data['rows'])==3
    assert all(len(p)==3 and all(type(x)is int and 0<=x<=16 for x in p)for p in data['plans'])
    assert all(len(r[-1])==36 for r in data['rows'])
    for i,(a,b,u) in enumerate(data['plans']):
        rate=24*v-2*a*g-2*b*h-60*u*(states.min(1)>3)
        bound=maximum(rate)-(24-2*a)*P[:,0]-(24-2*b)*P[:,1]
        rows=[r[-1][i]for r in data['rows']]
        assert all(len(r)==37 and all(type(x)is int and abs(x)<3*10**7 for x in r)for r in rows)
        weights=np.array(rows,dtype=np.int64)
        req=24*(P@weights.T)-1000000*bound[:,None]
        assert req.min()>=0,(a,b,u,req.min())
    print('PASS bridge3 108 rows, 14301 marked vertices',flush=True)

def check_edges(hub):
    label='hub'if hub else 'state'
    z=np.loadtxt(root/(label+'prices.csv'),dtype=np.int64,delimiter=',')
    assert z.shape==((42,140)if hub else(69,141))
    prices=z[:,-138:]
    plans=z[:,:-138]
    assert prices.min()>=-10**7 and prices.max()<=10**7
    assert plans.min()>=0 and plans.max()<=20
    rhs=np.empty((len(W),len(prices)),dtype=np.int64)
    duplicate=f(np.repeat(np.arange(1,8)[:,None],2,axis=1))[B[:,0]-1]
    for plan in sorted(set(map(tuple,plans))):
        if hub:
            u,k=plan
            assert 1<=k<=4
            rate=8*v-u*duplicate-2*k*g
            constant=(880-220*k)*W.sum(1)+(220*k-120*u)*W[:,0]
        else:
            u,k,b=plan
            assert 0<=b<=4 and 1<=k<=12 and 2*b<=k
            rate=24*v-6*b*h-2*k*g-60*u*(states.min(1)>3)
            constant=(2640-220*k)*W.sum(1)+(220*k-660*b)*W[:,0]
        rhs[:,np.all(plans==plan,axis=1)]=1000000*(maximum(rate)-constant)[:,None]
    for labels in permutations((1,2,3)):
        pairs=combinations((0,*labels),2)
        table=np.column_stack([basis(W[:,i,None],W[:,j,None],a)for i,j in pairs for a in [False,True]])
        margin=(8 if hub else 24)*(table@prices.T)-rhs
        assert margin.min()>=0,(label,labels,margin.min())
    print('PASS',label,len(prices),'rows, 14301 marked vertices, six permutations',flush=True)

if __name__=='__main__':
    check_edges(True)
    check_edges(False)
    check_bridge()

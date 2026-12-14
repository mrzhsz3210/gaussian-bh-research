"""Exact deterministic radial inequalities for two labelled pairs, and interval costs."""
from fractions import Fraction as Q
from itertools import product,combinations,combinations_with_replacement as comb
from functools import lru_cache
from math import lcm
from pathlib import Path
import sys,json
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'.deps'),str(root/'advance/critical'),str(root/'next/seven')]
import numpy as np
from chamber import g
K=range(1,7)
knots=sorted({Q(i,j) for i in K for j in K if i<=j})
mult=10**6

@lru_cache(None)
def vertices():
    raw={(Q(1),)}
    ratios={0,*knots,*(1/u for u in knots)}
    for _ in range(3):
        raw={tuple(sorted((*w,a*t),reverse=True)) for w in raw for a in w for t in ratios if a*t<=1}
    pairs=set()
    for w in raw:
        den=lcm(*(x.denominator for x in w))
        v=tuple(int(x*den) for x in w)
        for i,j in combinations(range(4),2):
            pairs.add((v[i],v[j])+tuple(v[k] for k in range(4) if k not in (i,j)))
    W=np.array(sorted(pairs),np.int64)
    assert len(raw)==3729 and len(W)==21157 and W.max()<=1000
    cuts=np.array([int(60*x) for x in knots],np.int64)
    def price(i,j,anti=False):
        x=W[:,i,None];y=W[:,j,None]
        if anti:
            return np.minimum(60*x,cuts[:-1]*y)-np.minimum(60*y,cuts[:-1]*x)
        return np.minimum(60*np.minimum(x,y),cuts*np.maximum(x,y))
    P=np.c_[60*W[:,:2].sum(1),60*W[:,2:].sum(1),price(0,1),price(2,3),
            sum(price(i,j) for i in [0,1] for j in [2,3]),sum(price(i,j,True) for i in [0,1] for j in [2,3])]
    assert P.shape[1]==49 and abs(P).max()<=240000
    t=(W[:,:,None]*np.arange(1,7)).reshape(-1,24)
    order=t.argsort(1)
    width=np.diff(np.take_along_axis(t,order,axis=1),axis=1,prepend=0)
    # Codes of four truth bins, zero-indexed. Ties create empty intervals.
    digit=7**(order//6)
    codes=np.cumsum(digit,axis=1)-digit
    return P,codes,width

@lru_cache(None)
def payoffs():
    z=np.array(list(product(range(1,8),repeat=4)))
    q=np.array(list(comb(range(7,1,-1),2)))
    y=(q[:,:,None]<=np.arange(1,7)).sum(1)
    def payoff(b):
        k=(b[:,:,None]<=np.arange(1,7)).sum(1)
        v=np.zeros((len(b),21),np.int64)
        for r in K:
            mask=(k[:,r-1,None]+y[None,:,r-1]>=r)
            v=np.where(mask,k[:,r-1,None]*(60//r),v)
        return v
    single=payoff(np.arange(1,8)[:,None])
    double=payoff(np.tile(np.arange(1,8)[:,None],(1,2)))
    ind=z[:,::-1]-1
    base=payoff(z)
    return (8*base,2*(single[ind[:,0]]+single[ind[:,1]]),double[ind[:,0]]+double[ind[:,1]],
            2*(single[ind[:,2]]+single[ind[:,3]]),double[ind[:,2]]+double[ind[:,3]])

@lru_cache(None)
def maximum(a,b,c=4,d=0):
    assert all(type(x)is int and 0<=x<=6 for x in (a,b,c,d))
    P,codes,width=vertices()
    v,x,y,t,u=payoffs()
    r=v-a*x-b*y-c*t-d*u
    assert abs(r).max()<=5000
    table=np.zeros((len(codes),21),np.int64)
    for k in range(24):
        table+=r[codes[:,k]]*width[:,k,None]
        j=0
        for p in range(6):
            end=j+6-p
            table[:,j:end]=np.maximum.accumulate(table[:,j:end],axis=1)
            if p:table[:,j:end]=np.maximum(table[:,j:end],table[:,j-(6-p):j])
            j=end
    return table[:,-1]-(8-2*a-2*b)*P[:,0]-(8-2*c-2*d)*P[:,1]

def price(a,b,coeff,adjust=False,c=4,d=0):
    P=vertices()[0]
    v=np.array(coeff,dtype=np.int64)
    assert len(v)==49 and all(type(x) is int and abs(x)<30000000 for x in coeff)
    gap=mult*maximum(a,b,c,d)-8*(P@v)
    loss=max(0,int(np.max(-((-gap)//(8*(P[:,0]+P[:,1]))))))
    if not adjust:assert loss==0
    else:
        v[0]+=loss;v[1]+=loss
    assert np.max(mult*maximum(a,b,c,d)-8*(P@v))<=0
    return list(map(int,v))

def expected(v,l,h,D):
    def value(k,s):
        c={u:Q(v[k+i],mult) for i,u in enumerate(knots)}
        assert all(z<=0 or u==1 for u,z in c.items())
        return int((mult*g(c,Q(s,20))).upper().ceil().unique_fmpz())
    return 2*(v[0]+v[1])+max(value(2,l),value(2,h))+max(0,value(14,D))+4*max(0,value(26,D))

def export(infile,outfile):
    data=json.loads(Path(infile).read_text())
    params=data['factors']
    assert all(0<=x<=6 for pair in params for x in pair)
    with open(outfile,'w')as f:
        print(len(params),file=f)
        for a,b in params:print(a,b,file=f)
        count=0
        for D,l,h,rows in data['rows']:
            assert len(rows)==len(params)
            upper=[]
            for (a,b),row in zip(params,rows):
                v=price(a,b,row)
                upper.append(expected(v,l,h,D));count+=1
            print(D,l,h,*upper,file=f)
        print('PASS',count,'path inequalities on',len(vertices()[0]),'marked vertices each')
if __name__=='__main__':export(sys.argv[1],sys.argv[2])



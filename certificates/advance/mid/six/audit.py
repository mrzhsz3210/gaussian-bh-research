"""Finite local checks, input and output checks, without floating-point tolerances."""
from collections import Counter
from fractions import Fraction
from itertools import product
from hashlib import sha256
from pathlib import Path
import numpy as np
from tables import levels,A,P,Q,L,E

assert __debug__

from itertools import combinations
from tail import weights

def bh(truth,alts):
    r=max([0]+[j for j,b in enumerate(sorted(truth+alts),1) if b<=j])
    return 60*sum(i<=r for i in truth)//max(1,r)

def shifted():
    count=0
    alts=list(product(range(1,8),repeat=3))
    for truth in product(range(1,8),repeat=3):
        oracle=max([0]+[60*j//(j+m) for j,b in enumerate(sorted(truth),1)
                         for m in range(4) if b<=j+m])
        assert oracle==max(bh(truth,v) for v in alts)
        act=[range(b,min(7,b+1)+1) for b in truth]
        for actual in product(*act):
            for v in alts:
                count+=1
                loss=oracle-bh(actual,v)
                assert loss>=0
                a,b,c=truth
                if a<=4 and min(b,c)>=6 and max(b,c)==7:
                    assert loss>=60//a-bh((a,7,7),v)
    print('PASS shifted truth and helper bins',count)

def switches():
    paths=np.array([a for a in product(range(2,6),repeat=4)
                    if tuple(sorted(a)) in (a,a[::-1])],dtype=np.int64)
    assert len(paths)==66
    move=np.stack([(paths[:,t]>j)&(paths[:,t+1]<=j)
                   for t,j in [(0,2),(0,3),(0,4),(1,3),(1,4),(2,4)]],axis=1)
    # loss intercept, number of charged helpers, six switch coefficients
    facets=[(1,3,(0,0,0,0,0,1)),(1,1,(1,0,0,1,0,1)),(2,2,(1,0,0,1,1,1)),
            (3,3,(2,0,0,0,0,1)),(3,3,(0,0,0,0,2,3)),
            (4,3,(2,0,0,0,1,2)),(4,3,(1,0,0,0,2,3)),(4,3,(0,0,0,1,3,3)),
            (4,3,(0,0,0,2,3,2)),(4,2,(3,2,0,1,3,3)),
            (5,3,(0,0,1,2,4,3)),(5,3,(2,0,1,0,2,3)),(7,3,(0,2,3,4,6,3))]
    ids=np.indices((66,66,66)).reshape(3,-1)
    bins=np.sort(paths[ids],axis=0)
    loss=np.zeros(ids.shape[1],dtype=np.int64)
    for r in range(1,5):
        rank=np.maximum.reduce([np.ones_like(loss)]+[(bins[j-2,:,r-1]<=j)*j for j in range(2,5)])
        loss+=12//r-(rank>=r)*(12//rank)
    for t,m,c in facets:
        cost=move@np.array(c)
        for subset in combinations(range(3),m):
            assert np.all(loss+sum(cost[ids[i]] for i in subset)>=t)
    print('PASS monotone switch triples',loss.size,'facets',len(facets))
    weights()
    print('PASS 343 truth states and 11 pairwise majorants')

def check():
    rows=list(levels())
    prev=Fraction(81,125)
    data=Path('inputs.bin')
    raw=np.memmap(data,mode='r',dtype='<i8')
    assert raw[0]==len(rows)==436
    n=A+2
    sine=raw[1:n]
    assert np.all(sine==sine[::-1]) and sine[0]==0 and sine[A//2]==Q
    assert np.all(np.diff(sine[:A//2+1])>=0)
    cdf=raw[n:n+8*L+1]
    assert cdf[0]==P//2 and cdf[-1]==P and np.all(np.diff(cdf)>=0)
    d=raw[n+8*L+1:].reshape(len(rows),-1)
    assert d.shape[1]==9+3*(A//2+1)+21*(A+1)
    g=d[:,9:9+3*(A//2+1)].reshape(len(rows),3,-1)
    assert np.all(g[:,:,0]==P) and np.all(g[:,:,-1]==0) and np.all(np.diff(g,axis=2)<=0)
    pair=d[:,9+3*(A//2+1):].reshape(len(rows),21,A+1)
    assert np.all(np.diff(pair,axis=2)<=0)
    assert np.all(abs(d[:,3:9])<41*Q//10)
    assert np.all(np.diff(d[:,3:9],axis=1)>0)
    inputs=Path('inputs.txt').read_text().splitlines()
    outputs=Path('certificate.txt').read_text().splitlines()
    assert len(outputs)==len(inputs)==len(rows)
    record={}
    for line in outputs:
        start,i,n,total,goal=line.split()
        assert start=='OK' and int(i) not in record
        record[int(i)]=(int(n),int(total),int(goal))
    for i,l,r in rows:
        assert prev==r and r>l and 6*l>5*r
        prev=l
        assert inputs[i-1].split()==[str(i),str(int(d[i-1,1]))]
        n,total,goal=record[i]
        assert n in (32,64,128,256,512) and total>=2434 and goal==d[i-1,1]
        assert int(d[i-1,0])==i and abs(int(d[i-1,2])-P*6/r)<1
        assert 0<P*6*l/r and goal>=P*6*l/r-2
        row=pair[i-1]
        for idx,(u,v) in enumerate((u,v) for u in range(1,7) for v in range(u,7)):
            assert row[idx,0]==u*P
            assert abs(int(row[idx,-1])-max(0,(u+v-6/r)*P))<=E
            assert abs(int(row[idx,A//2])-u*v*r*P/6)<=E
    assert prev==Fraction(1,1000)
    print('PASS q = [1/1000,81/125], levels',len(rows),'truth boxes',sum(t[1] for t in record.values()))
    print('Depth counts',sorted(Counter(t[0] for t in record.values()).items()))
    print('inputs.bin SHA256',sha256(data.read_bytes()).hexdigest())

if __name__=='__main__':
    shifted()
    switches()
    check()



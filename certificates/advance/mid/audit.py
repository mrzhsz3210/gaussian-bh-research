"""Finite local checks, input and output checks, without floating-point tolerances."""
from collections import Counter
from fractions import Fraction
from itertools import product
from hashlib import sha256
from pathlib import Path
import numpy as np
from tables import levels,A,P,Q,L,E

assert __debug__

def bh(truth,x,y):
    bins=truth+(x,y)
    r=max([0]+[j for j,b in enumerate(sorted(bins),1) if b<=j])
    return 60*sum(i<=r for i in truth)//max(1,r)

def shifted():
    count=0
    for truth in product(range(1,7),repeat=3):
        oracle=max([0]+[60*j//(j+m) for j,b in enumerate(sorted(truth),1)
                         for m in range(3) if b<=j+m])
        assert oracle==max(bh(truth,x,y) for x,y in product(range(1,7),repeat=2))
        act=[range(b,min(6,b+1)+1) for b in truth]
        for actual in product(*act):
            for x,y in product(range(1,7),repeat=2):
                count+=1
                loss=oracle-bh(actual,x,y)
                assert loss>=0
                a,b,c=truth
                if a<=3 and min(b,c)>=5 and max(b,c)==6:
                    B=max(x,y)<=3
                    D=min(x,y)<=2 or B
                    assert loss>=[30*D+10*B,30*(not D)+10*B,20*(not B)][a-1]
                if max(a,b)<=3 and c==6 and max(x,y)<=4:
                    assert loss>=10
                if a==4 and b in (3,4) and c==6 and max(x,y)>4:
                    assert loss>=30
    print('PASS shifted truth bins and both helper bins',count)

def switches():
    def events(x):
        return (int(x[0]>1==x[1]),int(x[0]==3 and x[1]<=2),int(x[1]==3 and x[2]<=2))
    for x,y in product(product(range(1,4),repeat=3),repeat=2):
        a,b,c=events(x)
        d,e,f=events(y)
        loss=sum(60//r-bh((r,6,6),v+1,w+1) for r,(v,w) in enumerate(zip(x,y),1))
        assert loss>=10*max(0,1-a-c,1-d-f,1-c-f,
                            2-b-e-2*(c+f),5-3*(a+d)-4*(b+e)-2*(c+f))
    print('PASS switch path pairs 729')

def check():
    rows=list(levels())
    prev=Fraction(307,500)
    data=Path('inputs.bin')
    raw=np.memmap(data,mode='r',dtype='<i8')
    assert raw[0]==len(rows)==209
    n=A+2
    sine=raw[1:n]
    assert np.all(sine==sine[::-1]) and sine[0]==0 and sine[A//2]==Q
    assert np.all(np.diff(sine[:A//2+1])>=0)
    cdf=raw[n:n+8*L+1]
    assert cdf[0]==P//2 and cdf[-1]==P and np.all(np.diff(cdf)>=0)
    d=raw[n+8*L+1:].reshape(len(rows),-1)
    assert d.shape[1]==8+3*(A//2+1)+15*(A+1)
    g=d[:,8:8+3*(A//2+1)].reshape(len(rows),3,-1)
    assert np.all(g[:,:,0]==P) and np.all(g[:,:,-1]==0) and np.all(np.diff(g,axis=2)<=0)
    pair=d[:,8+3*(A//2+1):].reshape(len(rows),15,A+1)
    assert np.all(np.diff(pair,axis=2)<=0)
    assert np.all(abs(d[:,3:8])<24*Q//10)
    assert np.all(np.diff(d[:,3:8],axis=1)>0)
    inputs=Path('inputs.txt').read_text().splitlines()
    outputs=Path('certificate.txt').read_text().splitlines()
    assert len(outputs)==len(inputs)==len(rows)
    record={}
    for line in outputs:
        start,i,n,total,goal=line.split()
        assert start=='OK' and int(i) not in record
        record[int(i)]=(int(n),int(total),int(goal))
    for i,l,r in rows:
        assert prev==r and r>l and 5*l>4*r
        prev=l
        assert inputs[i-1].split()==[str(i),str(int(d[i-1,1]))]
        n,total,goal=record[i]
        assert n in (32,64,128,256,512) and total>=2434 and goal==d[i-1,1]
        assert int(d[i-1,0])==i and abs(int(d[i-1,2])-P*5/r)<1
        assert 0<P*5*l/r and goal>=P*5*l/r-2
        row=pair[i-1]
        for idx,(u,v) in enumerate((u,v) for u in range(1,6) for v in range(u,6)):
            assert row[idx,0]==u*P
            assert abs(int(row[idx,-1])-max(0,(u+v-5/r)*P))<=E
            assert abs(int(row[idx,A//2])-u*v*r*P/5)<=E
    assert prev==Fraction(1,20)
    print('PASS q = [1/20,307/500], levels',len(rows),'truth boxes',sum(t[1] for t in record.values()))
    print('Depth counts',sorted(Counter(t[0] for t in record.values()).items()))
    print('inputs.bin SHA256',sha256(data.read_bytes()).hexdigest())

if __name__=='__main__':
    shifted()
    switches()
    check()

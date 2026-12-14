"""One monotone alternative. Median restrictions apply on either orientation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'night'/'finite6'/'top'))
from multi import labels,multisets,states,F,read,SCALE,basis,edges,np
from functools import cache
from bank import make
from certify import compile_at,encode,P,lower
from subprocess import Popen,PIPE
assert __debug__

@cache
def bounds(q):
    R,oracle=states(6,5,q)
    b=np.array(list(multisets(range(13),5)))
    b=b[b[:,0]+b[:,-1]<13]
    c=np.array(labels(6,q))
    j=np.arange(1,6)
    def branch(t):
        pure=np.max((c[t]<=j)*j,axis=1)
        more=np.max((c[t]<=j+1)*j,axis=1)
        value=60*more//(more+1)
        def score(m):
            small=np.where((pure>0)&(pure+1<m),60,value)
            large=np.where(pure>0,60,np.where(more+1>=m,value,0))
            return small,large
        return [score(m) for m in range(2,8)]
    A,B=branch(b),branch(12-b[:,::-1])
    v=np.array([np.maximum(x+w,y+z) for (x,y),(z,w) in zip(A,B)])
    assert np.all(v<=oracle)
    return R,v

def rhs(q,ms):
    R,v=bounds(q)
    return R,v[np.array(ms)-2].max(0)

def verify(path,ms):
    l,r,p=read(6,path)
    assert F(3,5)<l<r<=F(63,100) and 5*r<=6*l
    R,y=rhs(r,ms)
    margin=R@p-SCALE*y
    assert min(margin)>=0
    print('median',*ms,'states',len(y),'margin',min(margin),flush=True)
    return l,r,p

def run_case(dest,path,ms,A):
    l,r,p=verify(path,ms)
    exe=compile_at(dest,6,A)
    binary=dest/'inputs.bin'
    make(binary,r,6,A)
    with binary.open('ab') as f:f.write(encode(6,p,l,r))
    print('checking K 6 level',l,r,'A',A,flush=True)
    with Popen([str(exe)],cwd=dest,stdout=PIPE,text=True) as job:
        for line in job.stdout:
            print(line.strip(),flush=True)
            last=line.split()
        if job.wait():raise ArithmeticError('rejected angular bound')
    assert last[:2]==['PASS','boxes'] and int(last[4])<int(last[6])==int(6*P*SCALE*lower(6,l))
    return int(last[2])


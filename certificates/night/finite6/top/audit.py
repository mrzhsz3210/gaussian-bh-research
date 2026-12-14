"""Independent pure-Python check of the prices and the angular log roster."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement as sorted_states,permutations
from math import lcm
from pathlib import Path
import sys
S=10**6
P=2**30

def check(valid):
    if not valid:raise ArithmeticError('rejected')

def price(d,coeffs):
    C=[0]*(d*d*d)
    expected=0
    for i in sorted_states(range(1,d+1),3):
        j=tuple(sorted(d-x if x<d else d for x in i))
        if i>j:continue
        p=coeffs[expected]
        expected+=1
        for a,b,c in permutations(i):
            C[(a-1)*d*d+(b-1)*d+c-1]+=p
    check(expected==len(coeffs) and sum(map(abs,coeffs))<=200*S)
    for stride in (1,d,d*d):
        for pos in reversed(range(len(C))):
            if (pos//stride)%d+1<d:C[pos]+=C[pos+stride]
    return [a+b for a,b in zip(C,reversed(C))]

def pointwise(K,n,r,cuts,price):
    d=len(cuts)-1
    unit=lcm(*range(1,K+1))
    ranks=range(1,K+1)
    passes=[[int((cuts[i]+cuts[i+1])*K<=2*s*r) for i in range(d)] for s in ranks]
    def oracle(t):
        best=0
        for s,row in enumerate(passes,1):
            j=min(s,sum(row[i] for i in t))
            if s-j<=K-n:best=max(best,(unit*j)//s)
        return best
    count=0
    triples=list(combinations(range(n),3))
    for b in sorted_states([k for k in range(d) if cuts[k+1]>cuts[k]],n):
        ordinary=oracle(b)
        reflected=oracle(tuple(d-1-k for k in b))
        cost=sum(price[b[i]*d*d+b[j]*d+b[k]] for i,j,k in triples)
        check(6*len(triples)*S*(ordinary+reflected)<=unit*cost)
        count+=1
    return count

def audit(K):
    rows=Path(f'proof{K}.txt').read_text(encoding='utf-8-sig').splitlines()
    log=iter(rows)
    root=Path('prices')/str(K)
    covered=[]
    start=None
    total=cases=layers=segments=0
    for folder in sorted(root.iterdir()):
        group=list(map(int,folder.name))
        covered.extend(group)
        check(next(log).split()==['truth','counts',*folder.name])
        previous=None
        for file in sorted(folder.glob('*.txt')):
            a,b,den,*cost=map(int,file.read_text().split())
            l,r=F(a,den),F(b,den)
            check(F(1,2)<l<r<=F(K,K+K//2))
            if start is None:start=l
            check((previous if previous is not None else start)==l)
            previous=r
            segments+=1
            cuts=sorted(abs(shift-i*r/K) for shift in (0,1) for i in range(K+1))
            C=price(len(cuts)-1,cost)
            for n in group:
                line=next(log).split()
                check(line[:3]==['PASS','n',str(n)] and int(line[-1])>=0)
                cases+=pointwise(K,n,r,cuts,C)
            meta=next(log).split()
            check(meta[:6]==['checking','K',str(K),'level',str(l),str(r)])
            A=int(meta[-1])
            check(A in [4096,8192,16384,32768])
            layer=32
            cells=sum(k<=i+j+1 and i+j+k<64 for i,j,k in sorted_states(range(32),3))
            count=0
            while cells:
                line=next(log).split()
                check(layer<A and line[:5]==['grid',str(layer),'tested',str(cells),'pending'])
                layers=max(layers,layer)
                count+=cells
                layer*=2
                pending=int(line[5])
                check(0<=pending<=8*cells)
                cells=pending
            line=next(log).split()
            goal=6*P*S*min(3*l-1,l*(1+F(K//2,K)),1)
            check(line[:4]==['PASS','boxes',str(count),'upper'])
            check(int(line[4])<int(line[6])==goal//1)
            total+=count
        check(previous==F(K,K+K//2))
    check(sorted(covered)==list(range(3,K)))
    check(next(log)==f'PASS K {K} from {start} to {previous} segments {segments} boxes {total}')
    check(next(log,None) is None)
    check(F(2,K)*sum(F(1,i) for i in range(1,K+1))<min(3-1/start,1+F(K//2,K)))
    print('PASS K',K,'from',start,'segments',segments,'states',cases,'boxes',total,'depth',layers,flush=True)

if __name__=='__main__':
    for K in map(int,sys.argv[1:]):audit(K)

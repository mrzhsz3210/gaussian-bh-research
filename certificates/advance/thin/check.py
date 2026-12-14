"""Exact BH, coverage and bivariate checks for the tagged-pair inequalities."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement as comb,product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gate'))
from verify import certify

assert __debug__
pairs=list(comb(range(1,7),2))
def read(name):
    path=Path(name+'.txt')
    lines=path.read_text().splitlines()
    print(name,sha256(path.read_bytes()).hexdigest())
    assert len(lines)==13 and lines[0]=='12'
    return [list(map(int,line.split())) for line in lines[1:]]
def prices(row):
    assert len(row)==128 and row[125:127]==[0,0] and max(map(abs,row))<=300000
    p=dict(zip((x+(t,) for x in pairs for t in range(1,7)),row))
    norm=0
    for a in product(range(1,7),repeat=3):
        def term(v):
            i,j,k=[b+c for b,c in zip(a,v)]
            return (-1)**sum(v)*p.get((min(i,j),max(i,j),k),0)
        norm+=abs(sum(term(v) for v in product((0,1),repeat=3)))
    assert norm<=10**7
    print('difference norm',norm)
    return p

def main():
    tables=[read(s) for s in ['first','second','x2','x3','y2']]
    grid=sorted(set(x for p in tables[2] for x in p[:2]))
    assert grid[0]==0 and grid[-1]==10**6
    for l,h in zip(grid,grid[1:]):
        end=0
        for a,b in sorted(q[:2] for p,q in zip(*tables[2:4]) if p[0]<=l and p[1]>=h):
            assert a<=end
            end=max(end,b)
        assert end>=h
    count=0
    worst=Q(0)
    for i,(a,b,p,q,u) in enumerate(zip(*tables),1):
        assert p[:2]==u[:2]
        A,B=prices(a),prices(b)
        for x,y in product(pairs,repeat=2):
            for s in range(1,7):
                r=max([0]+[j for j,v in enumerate(sorted(x+y+(s,)),1) if j>=v])
                V=sum(v<=r for v in x+y)
                z=sum(A[x+(v,)] for v in y)+sum(B[y+(v,)] for v in x)
                if s>2:z+=sum(p[v+1] for v in x)+sum(u[v+1] for v in y)
                if s>3:z+=sum(q[v+1] for v in x)
                assert z*max(1,r)>=2*48000*V
                count+=1
        for row in (p,q,u):
            assert len(row)==11 and row[8:10]==[0,0]
            boxes,ub=certify(row)
            print('gate',i,boxes,ub,'target',1000*row[-1],flush=True)
        bound=Q(a[-1]+b[-1]+p[-1]+q[-1]+u[-1],4800000)
        assert bound<Q(501,10000)
        worst=max(bound,worst)
        print('FDR upper',i,bound,flush=True)
    print('PASS',count,'discrete cases and 36 gates, combined upper bound',worst)

if __name__=='__main__':main()


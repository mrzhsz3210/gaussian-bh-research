"""Integer state and compensation checks for five nulls and one distinguished edge."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,product
from fractions import Fraction as F
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root))
from join import check,norm
from wide.check import compare

bounds=[0,2400,3600,12000,114000,120000]
def load(name):
    rows=[list(map(int,s.split())) for s in Path(name).read_text().splitlines()]
    check(len(rows)==15)
    return rows

def classes(k):
    return [[t for t in combinations(range(5),k) if sum(i<2 for i in t)==j] for j in range(3)]
def verify():
    ts=load('triples.txt')
    gs=load('gates.txt')
    check(all(len(r)==118 and r[83]==0 and max(map(abs,r))<=250000 for r in ts))
    check(all(len(r)==98 and max(map(abs,r))<=150000 and r[-2]>=0 for r in gs))
    tri=classes(3)
    pairs=classes(2)
    check(list(map(len,tri))==[1,6,3] and list(map(len,pairs))==[3,6,1])
    count=0
    for j,(a,b) in enumerate(zip(bounds,bounds[1:])):
        T=ts[3*j:3*j+3]
        G=gs[3*j:3*j+3]
        check(all(r[:2]==([a,b] if j<4 else [120000-b,120000-a]) for r in G))
        for i in range(5):
            for l in range(33):
                check(sum(F(r[63+l],len(g)) for r,g in zip(G,pairs) for e in g if i in e)==0)
        for i,group in enumerate(pairs):
            for e in group:
                check(G[i][-2]==len(group)*G[2][-2])
                for l in (range(6) if i==2 else range(14,33)):
                    debit=sum(F(r[84+l],3*len(g)) for r,g in zip(T,tri) for t in g if set(e)<=set(t))
                    check(debit==F(G[i][30+l],len(group)))
        def prices(rows,groups,k,offset):
            coef=[]
            for r,g in zip(rows,groups):
                p=dict(zip(combinations_with_replacement(range(7),k),r[offset:]))
                if k==3:check(norm(p)<10**7)
                for t in g:coef.append((t,6//len(g),p))
            return coef
        one=prices(T,tri,3,0)
        two=prices(G,pairs,2,2)
        for x in product(range(7),repeat=5):
            u=sum(c*p[tuple(sorted(x[i] for i in t))] for t,c,p in one)
            v=sum(c*p[tuple(sorted(x[i] for i in t))] for t,c,p in two)
            for alt in range(7):
                m=max([0]+[r for r,w in enumerate(sorted(x+(alt,)),1) if w<r])
                rejected=sum(i<m for i in x)
                check(max(m,1)*(u+((alt>=2) if j<4 else (alt<2))*v)>=6*24000*rejected)
                count+=1
        total=sum(r[-1] for r in T+G)
        print('PASS range',a,b,'target',total,flush=True)
        check(total==144265)
    check(count==5*7**6)
    print('PASS labelled states',count,flush=True)
    compare(F(144265,24000*120))
    return ts,gs

if __name__=='__main__':verify()

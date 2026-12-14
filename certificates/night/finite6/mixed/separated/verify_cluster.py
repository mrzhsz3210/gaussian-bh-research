"""Exact discrete and angular compensation checks for four cluster partitions."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,product
from fractions import Fraction as F
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root))
from join import check,norm
from wide.check import compare

def pieces(k):
    return [[(k,0,2400)],[(k,2400,3600)],[(k,3600,12000)],[(k,12000,114000)],[(-k,0,6000)]]
plans={
 'T':pieces(2),
 'D':pieces(3),
 'M':pieces(2)[:2]+pieces(3)[2:]+[[(2,3600,114000),(3,0,3600)],[(-2,0,6000),(3,0,3600)]],
 'Q':pieces(2)[:4]+pieces(5)[4:]+[[(-2,0,6000),(5,0,114000)]]}
labels={'T':'xyBBB','D':'AABBB','M':'AABBC','Q':'xBBBB'}
def structural():
    from collections import Counter
    hist=Counter()
    edges=list(combinations(range(5),2))
    for flags in product(range(2),repeat=10):
        block=[{i} for i in range(5)]
        for (i,j),short in zip(edges,flags):
            if short:
                block[i].add(j)
                block[j].add(i)
        if any(block[i]!=block[j] for i in range(5) for j in block[i]):continue
        sizes=tuple(sorted(map(len,set(map(frozenset,block))),reverse=True))
        hist[sizes]+=1
    check(hist=={(5,):1,(4,1):5,(3,2):10,(3,1,1):10,(2,2,1):15,(2,1,1,1):10,(1,1,1,1,1):1})
    for case,pattern in zip("TDMQ",[(3,1,1),(3,2),(2,2,1),(4,1)]):
        check(tuple(sorted(Counter(labels[case]).values(),reverse=True))==pattern)
    print("PASS 1024 graphs, 52 equivalence relations, 7 cluster patterns",flush=True)

def group(case,k):
    def kind(t):
        if case=='M':
            if k==2:return 2 if t in ((0,1),(2,3)) else int(4 in t)
            return 2 if 4 not in t else int(t[:2] in ((0,1),(2,3)))
        return sum(i<(1 if case=='Q' else 2) for i in t)
    result=[[] for _ in range(2 if case=='Q' else 3)]
    for t in combinations(range(5),k):result[kind(t)].append(t)
    return result

def geometry(case):
    def mode(t):
        s={labels[case][i] for i in t}
        return len(t)-len(s)
    out=[]
    for k in (3,2):
        result=[]
        for g in group(case,k):
            m=set(map(mode,g))
            check(len(m)==1)
            result.append(m.pop())
        out.append(result)
    return out

def read(case):
    def load(tag):return [list(map(int,line.split())) for line in Path(case+'_'+tag+'.txt').read_text().splitlines()]
    tri=load('truth');gates=load('gate')
    check(all(len(row)==118 and row[83]==0 and max(map(abs,row))<=280000 for row in tri))
    check(all(len(row)==98 and max(map(abs,row))<=150000 and row[-2]>=0 for row in gates))
    if case=='M':
        for j,k in ((24,range(6)),(26,range(14,33))):
            z=gates[j-1]
            check(z[0]==z[-2]==0)
            bound=9*max([0]+z[2:30])+1000*(max(z[30+i] for i in k)+max(z[63:96]))
            check(bound<1000*z[-1])
    n=len(group(case,2))
    check(len(tri)==n*len(plans[case]) and len(gates)==n*sum(map(len,plans[case])))
    return tri,gates

def coverage(case):
    def allowed(c,s,a,b):
        v=c[abs(s)]
        return a<= (v if s>0 else 120000-v) <=b
    ranks=sorted({abs(s) for p in plans[case] for s,_,_ in p})
    ends=sorted({0,120000}|{t if s>0 else 120000-t for p in plans[case] for s,a,b in p for t in (a,b)})
    interior=[F(a+b,2) for a,b in zip(ends,ends[1:])]
    for values in combinations_with_replacement(sorted(ends+interior),len(ranks)):
        c=dict(zip(ranks,reversed(values)))
        check(any(all(allowed(c,*q) for q in p) for p in plans[case]))

def verify(case):
    coverage(case)
    tri,gates=read(case)
    tm,gm=geometry(case)
    groups=group(case,3)
    edges=group(case,2)
    n=len(groups)
    sizes=[len(g) for g in edges]
    def terms(rows,classes,k,offset):
        parts=[]
        for row,g in zip(rows,classes):
            price=dict(zip(combinations_with_replacement(range(7),k),row[offset:]))
            if k==3:check(norm(price)<10**7)
            check(12%len(g)==0)
            for t in g:parts.append((t,12//len(g),price))
        return parts
    off=total=0
    for u,plan in enumerate(plans[case]):
        T=tri[n*u:n*(u+1)]
        G=[gates[off+n*j:off+n*(j+1)] for j in range(len(plan))]
        off+=n*len(plan)
        check(sum(r[-1] for r in T)+sum(r[-1] for g in G for r in g)==144265)
        for (_,a,b),g in zip(plan,G):
            check(all(r[:2]==[a,b] for r in g))
            check(len({F(r[-2],sz) for r,sz in zip(g,sizes)})==1)
            for i in range(5):
                for k in range(33):
                    check(sum(F(r[63+k],len(h)) for r,h in zip(g,edges) for e in h if i in e)==0)
        for j,es in enumerate(edges):
            for e in es:
                for k in (range(6) if gm[j] else range(14,33)):
                    debit=sum(F(r[84+k],3*len(h)) for r,h in zip(T,groups) for t in h if set(e)<=set(t))
                    check(debit==sum(F(g[j][30+k],len(es)) for g in G))
        terms0=terms(T,groups,3,0)
        terms1=[terms(g,edges,2,2) for g in G]
        for x in product(range(7),repeat=5):
            def evaluate(items):return sum(k*p[tuple(sorted(x[i] for i in t))] for t,k,p in items)
            c=evaluate(terms0)
            prices=list(map(evaluate,terms1))
            for alt in range(7):
                r=max([0]+[j for j,w in enumerate(sorted(x+(alt,)),1) if w<j])
                active=sum(v for (s,_,_),v in zip(plan,prices) if (alt>=abs(s))==(s>0))
                check(max(1,r)*(c+active)>=12*24000*sum(w<r for w in x))
                total+=1
        print('PASS',case,'part',u+1,'gates',plan,'target',144265,flush=True)
    check(total==7**6*len(plans[case]))
    print('PASS',case,'states',total,'truth modes',tm,'gate modes',gm,flush=True)

if __name__=='__main__':
    structural()
    for case in sys.argv[1:] or plans:verify(case)
    compare(F(144265,24000*120))

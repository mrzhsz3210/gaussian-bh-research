"""Audit saved replay records using direct counts for each type of edge and triple."""
from pathlib import Path
from itertools import combinations_with_replacement
import re

def check(ok):
    if not ok:raise ArithmeticError('incomplete or inconsistent record')
def read(case,tag):
    return [list(map(int,s.split())) for s in Path(f'{case}_{tag}.txt').read_text().splitlines()]
def words(name):
    return iter(Path(name+'.txt').read_text(encoding='utf-8-sig').strip().splitlines())
def numbers(s):
    return list(map(int,re.findall(r'-?\d+',s)))
def counts(case):
    return {'T':(5,[2,1,0],[1,0,0]),'D':(5,[2,1,1],[1,0,1]),
            'M':(7,[0,1,1],[0,0,1]),'Q':(6,[2,1],[1,0])}[case]
P=1<<30
def first(kind):
    def keep(a,b,c):
        if kind==0:return a>=14
        if kind==1:return a<5 and b>=14
        return c<5
    return sum(z<=x+y+1 and x+y+z<64 and keep(x,y,z)
               for x,y,z in combinations_with_replacement(range(32),3))
def truth(case):
    rows=read(case,'truth')
    groups,tm,gm=counts(case)
    check(len(rows)==groups*len(tm))
    log=words('truth'+case)
    check(next(log)=='truth digest bf5081f5e2d706c291a096a045e64cf5fdef5d7d8f4f82e9209f239929735ad9')
    depth=total=0
    for j,t in enumerate(rows,1):
        kind=tm[(j-1)%len(tm)]
        check(next(log)==f'truth {case} {j} kind {kind} target {t[-1]}')
        boxes=first(kind);n=0
        for step in (32,64,128,256,512,1024,2048,4096,8192):
            a,b,c=numbers(next(log))
            check(a==step and b==boxes and 0<=c<=8*b)
            boxes=c;n+=b
            if not c:break
        check(not boxes)
        i,u,v=numbers(next(log))
        check(i==1 and u<v==3*P*t[-1])
        check(next(log)==f'PASS 1 rows denominator {3*P} boxes {n}')
        total+=n;depth=max(depth,step)
    check(next(log)==f'PASS truth {case} rows {len(rows)}' and next(log,None) is None)
    print('PASS',case,'truth rows',len(rows),'boxes',total,'depth',depth)
    return len(rows),total,depth

def gate(case):
    rows=read(case,'gate')
    groups,tm,gm=counts(case)
    n=groups+(2 if case=='M' else 1 if case=='Q' else 0)
    check(len(rows)==n*len(gm))
    log=words('gate'+case)
    check(next(log)=='gate digest f5ba65b68846e55b3981d50a734a7247798fef3beb18b385dbd02237446cc231')
    vis=[[] for _ in rows]
    depth=total=0
    for s in log:
        if s.startswith('PASS gate'):break
        check(s.startswith('gate '+case+' '))
        j,key,k,a,b,n,c,u,v=numbers(s)
        check(key==1 and 1<=j<=len(rows) and u<v==P*rows[j-1][-1])
        check(n in (32,64,128,256,512,1024,2048,4096,8192) and c>0)
        vis[j-1].append((k,a,b))
        total+=c;depth=max(depth,n)
    for j,(g,rec) in enumerate(zip(rows,vis),1):
        knots=[k for k,_,_ in rec]
        first=max(10,g[0])
        if case=="M" and j in (24,26):
            first=9
            idx=range(6) if j==24 else range(14,33)
            check(g[0]==g[-2]==0)
            check(9*max([0]+g[2:30])+1000*(max(g[30+i] for i in idx)+max(g[63:96]))<1000*g[-1])
        check(knots==sorted(set(knots)) and knots[0]==first and knots[-1]==g[1])
        check(rec==list(zip(knots,knots[:1]+knots,knots[1:]+knots[-1:])))
    nodes=len({k for rec in vis for k,_,_ in rec})
    count=sum(map(len,vis))
    check(s==f'PASS gate {case} distinct nodes {nodes} visits {count} boxes {total}' and next(log,None) is None)
    print('PASS',case,'gate rows',len(rows),'visits',count,'boxes',total,'depth',depth)
    return len(rows),total,depth,count
if __name__=='__main__':
    import sys
    cases=sys.argv[1] if len(sys.argv)>1 else 'TDMQ'
    ts=[truth(k) for k in cases]
    gs=[gate(k) for k in cases]
    print('PASS total states',sum(counts(k)[0]*7**6 for k in cases))
    for name,items in [('truth',ts),('gate',gs)]:
        print(name,'rows',sum(a[0] for a in items),'boxes',sum(a[1] for a in items),'max depth',max(a[2] for a in items))
    print('gate visits',sum(a[3] for a in gs))

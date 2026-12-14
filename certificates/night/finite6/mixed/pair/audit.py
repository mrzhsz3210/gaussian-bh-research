"""Check the coverage, signs and strict margins recorded in the supplied replay logs."""
from pathlib import Path
from itertools import combinations_with_replacement
import re

def check(ok):
    if not ok:raise ArithmeticError('bad record')
def read(name):
    return [list(map(int,s.split())) for s in Path(name+'.txt').read_text().splitlines()]
def numbers(s):
    return list(map(int,re.findall(r'-?\d+',s)))
def records(name):
    log=iter(Path(name+'_log.txt').read_text(encoding='utf-8-sig').strip().splitlines())
    for a,b in [(0,2400),(2400,3600),(3600,12000),(12000,114000),(114000,120000)]:
        check(next(log)==f'PASS range {a} {b} target 144265')
    check(next(log)=='PASS labelled states 588245')
    for _ in range(2):check(next(log).startswith('PASS '))
    check(next(log).startswith(name+' digest '))
    return log

T=read('triples');G=read('gates')
check(len(T)==len(G)==15)
for i in range(0,15,3):
    check(sum(v[-1] for v in T[i:i+3]+G[i:i+3])==144265)
    for a,b in zip(T[i:i+3],G[i:i+3]):
        check(len(a)==118 and len(b)==98)
    check(G[i][-2]==3*G[i+2][-2] and G[i+1][-2]==6*G[i+2][-2])
    for j in range(33):
        x,y,z=(a[84+j] for a in T[i:i+3])
        if j<=5:check(3*G[i+2][30+j]==z)
        if j>=14:check(3*G[i][30+j]==3*x+y and 3*G[i+1][30+j]==2*y+2*z)
        check(2*G[i][63+j]==2*G[i+2][63+j]==-G[i+1][63+j])
print('PASS angle and Gram terms')

P=1<<30
log=records('truth')
depth=total=0
for j,t in enumerate(T,1):
    short=5 if j%3==0 else 0
    check(next(log)==f'truth row {j} short limit {short} target {t[-1]}')
    boxes=sum(z<=x+y+1 and x+y+z<64
              for x,y,z in combinations_with_replacement(range(32),3)
              if y>=14 and (x<5 if short else x>=14))
    n=0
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
check(next(log)=='PASS truth rows 15' and next(log,None) is None)
print('PASS truth rows 15 boxes',total,'depth',depth)

log=records('gate')
visits=[[] for _ in G]
total=depth=0
for s in log:
    if s.startswith('PASS gate rows'):break
    check(s.startswith('gate row '))
    j,key,k,a,b,n,c,u,v=numbers(s)
    check(key==1 and 1<=j<=15 and u<v==P*G[j-1][-1])
    check(n in (32,64,128,256,512,1024,2048,4096,8192) and c>0)
    visits[j-1].append((k,a,b))
    total+=c;depth=max(depth,n)
for j,(g,rec) in enumerate(zip(G,visits),1):
    knots=[k for k,_,_ in rec]
    check(knots==sorted(set(knots)) and knots[0]==max(g[0],10) and knots[-1]==g[1])
    check(rec==list(zip(knots,knots[:1]+knots,knots[1:]+knots[-1:])))
    print('PASS gate row',j,'range',g[0],g[1],'nodes',len(rec))
nodes=len({k for rec in visits for k,_,_ in rec})
count=sum(map(len,visits))
check(s==f'PASS gate rows 15 distinct nodes {nodes} visits {count} boxes {total}' and next(log,None) is None)
print(s,'depth',depth)

"""Audit the recorded coverage and the angle transfer cancellations by a separate tabulation."""
from pathlib import Path
from fractions import Fraction
from itertools import combinations,product
import re

def check(c):
    if not c:raise ArithmeticError('audit failed')
rows=[list(map(int,line.split())) for line in Path('prices.txt').read_text().splitlines()]
log=iter(Path('log.txt').read_text(encoding='utf-8-sig').strip().splitlines())
check(next(log)=='input bf5081f5e2d706c291a096a045e64cf5fdef5d7d8f4f82e9209f239929735ad9')
check(next(log)=='PASS graph counts [1, 10, 15, 998]')
box=[(222,888),(222,888),(222,888),(22,288),(222,888),(22,288),(22,288),
     (0,224),(0,488),(1,888),(0,333),(0,(3,10,10))]
def expand(z):
    return list(z) if isinstance(z,tuple) else list(map(int,str(z).zfill(3)))
def numbers(line):
    return [int(y) for y in re.findall(r'-?\d+',line)]
total=depth=offset=0
for case,n in enumerate((1,3,3,3,2)):
    part=rows[offset:offset+n]
    check(sum(r[-1] for r in part)==143890)
    for i in range(33):
        p=[r[84+i] for r in part]
        if case==1:
            check(p[2]==0 if i<=2 else 3*p[0]+p[1]==p[1]+p[2]==0)
        elif case==2:
            check(p[1]+p[2]==0 if i<=2 else p[0]+p[1]==p[0]+2*p[2]==0)
        else:check(not any(p))
        if i==2:check(not any(p))
    line=next(log)
    check(line.startswith('PASS case ') and numbers(line)[:2]==[case,7**6] and numbers(line)[-1]==143890)
    for row in part:
        a,b=map(expand,box[offset])
        offset+=1
        check(next(log)==f'row {offset} box {a} {b} target {row[-1]}')
        check(any(x<y<z<x+y for x,y,z in product(*(range(4*i+1,4*j) for i,j in zip(a,b)))))
        m=sum(x<=y<=z<=x+y+1 for x,y,z in product(*(range(i,j) for i,j in zip(a,b))))
        count=0
        for size in (32,64,128,256,512,1024,2048,4096,8192):
            r,k,c=numbers(next(log))
            check(r==size and k==m and 0<=c<=8*k)
            count+=k;m=c
            if not c:break
        check(not m)
        j,u,v=numbers(next(log))
        check(j==1 and u<v==3*(1<<30)*row[-1])
        check(next(log)==f'PASS 1 rows denominator 3221225472 boxes {count}')
        total+=count;depth=max(depth,size)
        print('PASS row',offset,'boxes',count,'depth',size,'strict slack',Fraction(v-u,3<<30))
check(next(log)=='PASS all rows 12 central FDR < 14389/288000 uniform neighborhood')
check(next(log,None) is None and len(rows)==offset==12)
print('PASS 5 cases, labelled states',5*7**6,'rows',offset,'boxes',total,'maximum depth',depth)

"""Intersect the asymmetric and the independent radial exclusions on the original grid."""
import csv
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter

here=Path(__file__).resolve().parent
edges=list(combinations(range(4),2))
order=[[edges.index(tuple(sorted(uv)))for uv in combinations(perm,2)]for perm in permutations(range(4))]
def applies(p):
    a,b,c,d,e,f=p
    if a==2 and min(b,c,d,e,f)>=5:return 'short'
    if 3<=a<=4 and b>=5 and min(c,d,e,f)>=6:return 'one'
    return None
def main():
    assert __debug__
    with open(here.parent/'six/after_radial.csv',encoding='ascii') as f:
        header,*base=csv.reader(f)
    assert header==['12','13','14','23','24','34'] and len(base)==846
    verified=set((here/'after55.csv').read_text(encoding='ascii').splitlines())
    remain=[header]
    count=Counter()
    for row in base:
        if ','.join(row)not in verified:
            count['previous']+=1
            continue
        p=list(map(int,row))
        for a in order:
            result=applies([p[i] for i in a])
            if result:
                count[result]+=1
                break
        else:remain.append(row)
    text=''.join(','.join(row)+'\n'for row in remain)
    out=here/'after_single.csv'
    if out.exists():assert out.read_text(encoding='ascii')==text
    else:out.write_text(text,encoding='ascii')
    print('PASS',len(base),'classes, removed',dict(count),len(remain)-1,'remaining')
    print('Minima',dict(Counter(min(map(int,row))for row in remain[1:])))
if __name__=='__main__':main()


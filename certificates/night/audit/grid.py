"""Independently enumerate the original distance cover and check the joins.
This is a check of the inventory and all inclusions, not of the numerical
inequalities in each upstream program."""
from pathlib import Path
import csv,sys
from itertools import combinations,permutations
import numpy as np
here=Path(__file__).resolve().parent
night=here.parent
old=night.parent/'advance/critical'
sys.path[:0]=[str(night/'paths'),str(old),str(night.parent/'next/seven')]
def lattice():
    edges=list(combinations(range(4),2))
    cut=np.array([0,6,12,20,30,44,55,70,90,1000000],np.int64)
    x=np.indices([9]*6,dtype=np.int16).reshape(6,-1)
    L,H=cut[x],cut[x+1]
    valid=np.ones(x.shape[1],bool)
    for tri in combinations(range(4),3):
        ids=[edges.index(v)for v in combinations(tri,2)]
        for i in ids:valid&=L[i]<=sum(H[j]for j in ids if i!=j)
    for i in range(3):
        valid&=L[i]*L[5-i]<=sum(H[j]*H[5-j]for j in range(3)if j!=i)
    w=x[:,valid].astype(np.int64)
    base=9**np.arange(5,-1,-1,dtype=np.int64)
    def code(perm):
        rows=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
        return base@w[rows]
    values=set(map(int,np.minimum.reduce([code(p)for p in permutations(range(4))])))
    from scan import boxes
    original=set(boxes())
    assert len(values)==len(original)==4675 and values=={int(base@np.array(t))for t in original}
    print('PASS raw',valid.size,'geometric survivors',int(valid.sum()),'orbits',len(values))
    return original
def read(p):
    with p.open(encoding='utf-8-sig')as f:
        head,*rows=csv.reader(f)
    assert head[:6]==['12','13','14','23','24','34'],(p.name,head)
    v=set(tuple(map(int,row[:6]))for row in rows)
    assert len(v)==len(rows)
    return v
def main():
    assert __debug__
    current=lattice()
    routes=[(old/'open.csv',2852)]+[(night/'six'/(f+'.csv'),n) for f,n in [
        ('remaining',2351),('uncleared',1190),('residual',1023),('after_leaves',883),('after_radial',846)]]
    routes+=[(night/'paths'/(f+'.csv'),n)for f,n in [('after_single',551),('after_pairs',448),('after_x',318)]]
    routes.append((night/'six/after_state.csv',3))
    for file,n in routes:
        nxt=read(file)
        assert nxt<=current and len(nxt)==n
        print('PASS',file.name,'removed',len(current)-len(nxt),'remaining',len(nxt))
        current=nxt
    from final3 import cells
    assert set(cells)==current and len(cells)==3
    from tempfile import TemporaryDirectory
    from final3 import table
    with TemporaryDirectory()as d:table(Path(d))
    print('PASS final3 inputs match, unassigned classes 0')
if __name__=='__main__':main()

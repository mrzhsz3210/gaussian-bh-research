"""Cross-check deterministic and quadrature claims in twoside/paper.md."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'twoside'))
from table import slabs, z

assert __debug__


def bh(seq):
    return max([0]+[j for j,b in enumerate(sorted(seq),1) if b<=j])


def contraction():
    count = 0
    for c in (2,3,4):
        for seq in product(range(1,6),repeat=4):
            original = bh(seq)>0
            copied = sum(bh((seq[t],)*c+seq[c:])>0 for t in range(c))
            hits = sum(seq[p]<=c<seq[t] and all(k>4 for k in seq[c:])
                       for p,t in product(range(c),repeat=2))
            misses = sum(seq[p]<=l and seq[t]>l+1
                         for p,t,l in product(range(c),range(c),range(1,4)))
            assert copied-c*original>=Fraction(hits,c-1)-2*misses
            count += 1
    print('PASS contraction',count,'labelled states')


def pivot():
    count = 0
    for a,b,l in product(range(1,6),range(1,6),range(2,5)):
        new,old = bh((1,l,a,b)),bh((1,l+1,a,b))
        assert new==old or (l==new and old<new)
        if l==2:
            assert 2*(new>old)>=2-sum((k<=3)+(k<=4) for k in (a,b))
        if l==3:
            assert (new>old)<=sum(k<=3 for k in (a,b))
        if l==4:
            assert 2*(new>old)<=sum(k<=4 for k in (a,b))
        count += 1
    print('PASS pivot',count,'labelled states')


def mesh():
    cells = [cell for row in slabs() for cell in row]
    assert len(cells)==812
    assert (sum(y-x for x,y,*_ in cells)-(6-z[4])).contains(0)
    assert cells[0][0].overlaps(z[4]) and cells[-1][1].contains(6)
    assert all(x<y and all(m>0 or m.is_zero() for m in rest)
               for x,y,*rest in cells)
    for left,right in zip(cells,cells[1:]):
        assert left[1].overlaps(right[0])
    for x,y,*_ in cells:
        for t in z[1:]:
            assert x>t or y<t or x.overlaps(t) or y.overlaps(t)
    print('PASS mesh',len(cells),'cells, endpoints, breakpoints and weight signs')


if __name__=='__main__':
    contraction()
    pivot()
    mesh()

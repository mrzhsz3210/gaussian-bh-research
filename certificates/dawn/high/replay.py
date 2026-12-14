"""Reflected single-signal verification and separate integer audit at six tests."""
from median import run_case,read,Path,F
from audit import price
from itertools import combinations_with_replacement,combinations
from tempfile import TemporaryDirectory
from functools import cache

def integer_check(path,ms,l,r):
    a,b,p=read(6,path)
    assert (a,b)==(l,r) and 5*r<=6*l
    e=sorted(abs(i*r/6-j) for i in range(7) for j in (0,1))
    assert len(set(e))==14
    scores=price(13,list(map(int,p)))
    # Enumerate all ways that true bins can move as q falls from r to l.
    # In each case compute BH itself, then forget everything but the gate bin.
    lows=[next((j for j in range(1,7) if e[i+1]<=r*j/6),7) for i in range(13)]
    @cache
    def pay(bins):
        vals=[0]*8
        for mask in range(32):
            bins2=tuple(min(7,k+((mask>>i)&1)) for i,k in enumerate(bins))
            n=[sum(u<=j for u in bins2) for j in range(7)]
            for gate in range(2,8):
                k=max(j for j in range(7) if n[j]+(gate<=j)>=j)
                vals[gate]=max(vals[gate],60*n[k]//max(1,k))
        return vals
    n=0
    triples=list(combinations(range(5),3))
    for t in combinations_with_replacement(range(13),5):
        x=pay(tuple(lows[k] for k in t))
        y=pay(tuple(lows[12-k] for k in reversed(t)))
        bound=max(max(x[2:m+1])+max(y[m:]) for m in ms)
        cost=sum(scores[t[i]*169+t[j]*13+t[k]] for i,j,k in triples)
        assert cost>=10**6*bound
        n+=1
    return n

if __name__=='__main__':
    assert __debug__
    total=cells=0
    with TemporaryDirectory(dir='.') as tmp:
        for label,pts in [('23',[6210,6250,6290]),('4567',[6235,6237,6240,6244,6247,6250,6255,6260,6270,6290])]:
            ms=tuple(map(int,label))
            for i,j in zip(pts,pts[1:]):
                path=Path(__file__).parent/'prices'/label/f'{i}.txt'
                cells+=integer_check(path,ms,F(i,10000),F(j,10000))
                total+=run_case(Path(tmp).resolve(),path,ms,16384)
    print('PASS median cases K 6 boxes',total,'all states',cells)

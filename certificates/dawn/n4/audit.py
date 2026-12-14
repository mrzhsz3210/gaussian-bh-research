"""Check that every expected row and every endpoint of every cut interval passed."""
from pathlib import Path
from reproduce import base,read,batches,commands,hashes
from gate_tables import tables
import sys

def audit(which,part,paths):
    prices=read(which)
    groups=list(batches(which,part,prices))
    expect={};targets={}
    for count,(_,rows,g,j) in enumerate(groups,1):
        if part=='gate':
            for t,k,a,_,b,*_ in commands(g,j):
                expect[count,t,k]=(a,b)
                targets[count,t,k]=tables.P*rows[t-1][-1]
        else:
            for i,r in enumerate(rows,1):targets[count,i]=3*tables.P*r[-1]
    seen=set();replayed=set()
    count=total=depth=0
    gap=None
    for src in paths:
        batch=None
        checked=False
        for line in Path(src).read_text(encoding='utf-8-sig').splitlines():
            v=line.split()
            if not v:continue
            if v[0]in ('finite','tables'):continue
            if v[0]=='sha256':
                assert v[1]==hashes[part]
                checked=True
            elif v[0]=='batch':
                assert checked and batch is None
                batch=int(v[1])
                assert batch in range(1,len(groups)+1) and batch not in replayed
                assert v[2:]==[which,part,'rows',str(len(groups[batch-1][1]))]
                stage=boxes=next_boxes=0
                closed=False
            elif v[0]=='done':
                assert batch==int(v[1])
                if part=='triple':assert closed
                replayed.add(batch);batch=None
            elif v[0]=='stage'and part=='triple':
                assert batch is not None and not closed
                assert v[2::2]==['boxes','children']
                n,m,k=map(int,v[1::2])
                assert n==(32 if stage==0 else 2*stage)
                assert m>0 and (not stage or m==next_boxes)
                stage=n;boxes+=m;next_boxes=k;depth=max(depth,n)
            elif v[0]=='PASS'and part=='triple':
                assert batch is not None and not closed and stage and not next_boxes
                assert v[1:]==[str(len(groups[batch-1][1])),'rows','denominator',str(3*tables.P),'boxes',str(boxes)]
                closed=True;total+=boxes
            else:
                assert batch is not None
                if part=='gate':
                    assert v[0]=='PASS' and v[5::2]==['depth','boxes','top','target']
                    i,k,l,r=map(int,v[1:5])
                    n,m,top,goal=map(int,v[6::2])
                    key=batch,i,k
                    assert expect[key]==(l,r) and m>0 and 32<=n<=8192 and n&(n-1)==0
                    total+=m;depth=max(depth,n)
                else:
                    assert not closed and stage and not next_boxes and v[::2]==['OK','upper','target']
                    i,top,goal=map(int,v[1::2])
                    key=batch,i
                assert key not in seen and top<goal==targets[key]
                gap=min(gap,goal-top)if gap is not None else goal-top
                seen.add(key);count+=1
        assert batch is None and checked
    assert replayed==set(range(1,len(groups)+1))
    assert seen==set(targets)
    print('PASS',which,part,'bounds',count,'boxes',total,'depth',depth,'minimum raw gap',gap)

if __name__=='__main__':
    if sys.argv[1:]:
        which,part,*paths=sys.argv[1:]
        audit(which,part,paths)
    else:
        for which in ('wide','paired'):
            for part in ('triple','gate'):
                audit(which,part,[base/'logs'/f'{which}_{part}.txt'])

"""Cross-check the exported prices on labelled bins, independently of group counts."""
from itertools import product,combinations_with_replacement
from functools import lru_cache
from pathlib import Path
from review import integer_data
from rules import regions,domains,extra
import json

@lru_cache(None)
def model(name,g):
    sizes,_=regions()[name]
    m=len(sizes)
    group=[i for i,n in enumerate(sizes) for _ in range(n)]
    states=list(product(range(5),repeat=2))
    index=[]
    for i in range(3):
        peers=[j for j in range(3) if j!=i]
        other=[group[j] for j in peers]
        cols={j:1+4*sorted(set(other)).index(j) for j in other}
        blocks=[combinations_with_replacement(range(5),other.count(j)) for j in range(m)]
        nodes=list(product(*blocks))
        pos={}
        for a,b in states:
            label=tuple(tuple(sorted(x for j,x in zip(other,(a,b)) if j==c)) for c in range(m))
            pos[a,b]=2*nodes.index(label)
        jumps=[]
        for a,b,d in product(range(5),range(5),range(2)):
            base=pos[a,b]+d
            if a<4:jumps.append((base,pos[a+1,b]+d,cols[other[0]]+a))
            if b<4:jumps.append((base,pos[a,b+1]+d,cols[other[1]]+b))
            if d:jumps.append((base,base-1,-1))
        index.append((peers,cols,pos,jumps))
    checks=[]
    for x in product(range(5),repeat=4):
        # Sort to locate the last feasible rank.
        r=max([0]+[k for k,v in enumerate(sorted(x),1) if v<k])
        score=(600000//max(1,r))*(r-int(x[3]<r))
        flag=int(x[3]>1)
        if g<=0:
            if flag:score-=300000*(int(x[2]==0)-int(x[2]==1))
            flag=int(x[3]>2)
            if flag and x[2]==0:score-=600*g
        parts=[]
        for i,(peers,cols,pos,_) in enumerate(index):
            k=x[i]
            if k==4:continue
            row=[0]+([-1] if flag else [])
            for j in peers:row.extend(range(cols[group[j]]+x[j],cols[group[j]]+4))
            parts.append((group[i],k,row,pos[tuple(x[j] for j in peers)]+flag))
        checks.append((score,flag if parts else 0,parts))
    return group,index,checks

def check(key,proof,line):
    name=key[0]
    domain=list(domains(name))[int(key[1:3])]
    g=domain[0]
    W,U,nu=proof
    group,index,checks=model(name,g)
    m=len(nu)
    for score,d,parts in checks:
        cost=d*sum(nu)
        for s,k,row,v in parts:
            cost+=sum(W[s][k][p] for p in row)
            if k:cost+=U[s][k-1][v]
            if k<3:cost-=U[s][k][v]
        assert cost>=score
    info=list(map(int,line.split()[1:]))
    const=sum(sum(row[0] for row in W[i]) for i in group)
    assert info[4]==const+600*extra(domain,info[0])
    values={}
    for i,(peers,cols,_,jumps) in enumerate(index):
        s=group[i]
        slopes=[]
        for layer in U[s]:
            pay=[0]*len(W[s][0])
            for a,b,j in jumps:
                assert layer[a]>=layer[b]
                pay[j]=max(pay[j],layer[a]-layer[b])
            slopes.append(pay)
        for j in peers+[3]:
            t=group[j] if j<3 else m
            e=tuple(sorted((s,t)))
            for neg in (0,1):
                raw=values.setdefault((e,neg),[[0]*5 for _ in range(5)])
                for k,w in enumerate(W[s]):
                    for y in range(4 if j<3 else 1):
                        ids=range(cols[t]+y,cols[t]+4) if j<3 else [-1]
                        for z in ids:
                            raw[k][y]+=w[z]
                            if neg:
                                if k:raw[k][y]+=slopes[k-1][z]
                                if k<3:raw[k][y]-=slopes[k][z]
    export=[]
    for e,rg in regions()[name][1].items():
        export.extend(rg)
        for neg in (0,1):
            r=values[e,neg]
            def diff(x,y):
                if max(x,y)==4:return 0
                return r[x][y]+r[x+1][y+1]-r[x][y+1]-r[x+1][y]
            for x,y in combinations_with_replacement(range(5),2):
                export.append(diff(x,y)+(diff(y,x) if x!=y else 0))
    for i,v in enumerate(nu):
        export.append(v)
        for neg in (0,1):
            r=values[(i,m),neg]
            export.extend(r[x][0]-r[x+1][0] for x in range(4))
            export.append(0)
    assert export==info[7:],key

if __name__=='__main__':
    assert __debug__
    rows=integer_data()
    data=json.loads(Path('prices.json').read_text(encoding='utf8'))
    for key,line in rows.items():check(key,data[key],line)
    print('PASS labelled states',len(rows)*625,'and all exported prices')

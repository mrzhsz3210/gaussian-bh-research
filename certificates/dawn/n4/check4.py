"""Independent finite-state and input checks, no floating-point optimization."""
from itertools import combinations, combinations_with_replacement as comb, product

def verify(p):
    s=p['scale']
    gates=p['gates'];same=len(gates)==2
    assert len(gates) in (2,4) and s>0 and len(p['C'])==84
    prices=dict(zip(comb(range(7),3),p['C']))
    assert prices[6,6,6]==0
    for r in gates:
        assert len(r['W'])==28 and r['W'][-1]==0
        assert len(r['P'])==len(r['Q'])==33 and min(r['M'],r['nu'])>=0
    for i in range(0,len(gates),2):
        assert all(a+b==0 for a,b in zip(gates[i]['Q'],gates[i+1]['Q']))
    W=[dict(zip(comb(range(7),2),r['W'])) for r in gates]
    tags=p['tags']
    assert sorted(set(tags))==tags and all(1<=j<=6 for j in tags)
    ng=len(gates);m=len(tags)
    Q=p['cost']
    assert len(Q)==m+ng and all(len(v)==5 and min(v)>=0 for v in Q)
    ctx=list(product(comb(range(m+1),3),comb(range(3),2) if same else product(range(3),repeat=2)))
    d=len(ctx)
    assert len(p['U'])==5*d
    U=[dict(zip(ctx,p['U'][k*d:(k+1)*d])) for k in range(5)]
    # One-step oscillations of each potential
    for k,w in enumerate(U):
        for (z,a),value in w.items():
            for i in range(3):
                if z[i]==m:continue
                r=list(z);r[i]+=1
                assert 0<=value-w[tuple(sorted(r)),a]<=Q[z[i]][k]
            for i in range(2):
                if a[i]==0:continue
                r=list(a);r[i]-=1
                v=tuple(sorted(r) if same else r)
                assert 0<=value-w[z,v]<=Q[m+a[i]-1+(0 if same else 2*i)][k]
    total=0
    for b in comb(range(7),4):
        T=3*sum(prices[t] for t in combinations(b,3))
        w=[sum(u[t] for t in combinations(b,2))+6*r['nu'] for u,r in zip(W,gates)]
        for x,y in product(range(7),repeat=2):
            a=tuple(int(i>=2)+int(i>=3) for i in (x,y))
            if same:a=tuple(sorted(a))
            z=sorted((*b,x,y))
            R=max([0]+[i for i,v in enumerate(z,1) if v<i])
            V=sum(t<R for t in b)
            rhs=T
            for i,t in enumerate(a):
                rhs+=(1 if same else 2)*sum(w[(0 if same else 2*i)+j] for j in range(t))
            for i,t in enumerate(b):
                if t==6:continue
                u=tuple(sum(q>=v for v in tags) for q in b[:i]+b[i+1:])
                if t:rhs+=3*U[t-1][u,a]
                if t<5:rhs-=3*U[t][u,a]
            if b[0]==6:rhs=0
            assert 12*s*V <= (R or 1)*rhs,(b,x,y,12*s*V,(R or 1)*rhs)
            total+=1
    return total

def shift(v):
    assert len(v)==5
    return [(v[j-1] if j else 0)-2*(v[j] if j<5 else 0)+(v[j+1] if j<4 else 0) for j in range(6)]

def truth(p):
    P=list(map(sum,zip(*(r['P'] for r in p['gates']))))
    caps=[[0]*6 for _ in range(6)]
    for a,k in enumerate(p['tags']):
        for i,t in enumerate(shift(p['cost'][a])):caps[i][k-1]=t
    return [*p['C'],*P,*[x for v in caps for x in v],p['max']]

def gate(p,j):
    r=p['gates'][j]
    v=shift(p['cost'][len(p['tags'])+j])
    w=[x*2 for x in r['W']+r['P']+r['Q']]
    return [*r['bounds'],*w,*[x*(4//len(p['gates'])) for x in v],2*r['nu'],2*r['M'],2*r['max']]

def export(prices,folder,part):
    rows=[]
    for p in prices:
        assert verify(p)==10290
        if part=='triple':rows.append(truth(p))
        else:rows.extend(gate(p,i) for i in range(len(p['gates'])))
    assert len({p['lo'] for p in prices})==1 and len(rows)<=16
    with (folder/(part+'.txt')).open('w') as f:
        print(len(rows),prices[0]['lo'],file=f)
        for row in rows:print(*row,file=f)


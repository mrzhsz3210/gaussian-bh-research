"""Finite verification when the four true coordinates are split into two pairs."""
from itertools import product, combinations_with_replacement as comb
from check4 import shift

def contexts(tags,same):
    a=comb(range(3),2) if same else product(range(3),repeat=2)
    return list(product(range(len(tags)+1),comb(range(len(tags)+1),2),a))

def neighbors(key,tags,same):
    x,y,a=key
    d=len(tags)
    if x<d:yield (x+1,y,a),x
    for i,t in enumerate(y):
        if t<d:
            q=list(y);q[i]+=1
            yield (x,tuple(sorted(q)),a),d+t
    for i,t in enumerate(a):
        if t:
            q=list(a);q[i]-=1
            yield (x,y,tuple(sorted(q) if same else q)),2*d+t-1+(0 if same else 2*i)

def verify(p):
    s=p['scale']
    tags=p['tags'];d=len(tags)
    assert s>0 and sorted(set(tags))==tags and all(1<=i<=6 for i in tags)
    gates=p['gates'];ng=len(gates);same=ng==2
    assert ng in (2,4)
    assert len(p['truth'])==2
    ctx=contexts(tags,same)
    pairs=list(comb(range(7),2))
    triples=list(comb(range(7),3))
    u=[];C=[];R=[];W=[]
    for f in p['truth']:
        assert len(f['C'])==84 and f['C'][-1]==0
        assert len(f['R'])==28 and f['R'][-1]==0
        C.append(dict(zip(triples,f['C'])))
        R.append(dict(zip(pairs,f['R'])))
        assert len(f['U'])==5*len(ctx)
        q=f['cost']
        assert len(q)==2*d+ng and all(len(v)==5 and min(v)>=0 for v in q)
        n=len(ctx)
        u.append([dict(zip(ctx,f['U'][k*n:(k+1)*n])) for k in range(5)])
        for k,t in enumerate(u[-1]):
            for v in ctx:
                for z,j in neighbors(v,tags,same):
                    assert 0<=t[v]-t[z]<=q[j][k]
    assert len(p['JT'])==33
    cuts=p['cuts']
    assert cuts==sorted(set(cuts)) and (cuts[0],cuts[-1])==(0,120000)
    assert cuts[1]>=4 and cuts[-2]<=119996
    for r in gates:
        assert min(r['nu'],r['M'])>=0
        for field,n in (('P',33),('Q',33),('W',28),('H',len(cuts))):
            assert len(r[field])==3 and all(len(z)==n for z in r[field])
        assert len(r['max'])==3 and all(z[-1]==0 for z in r['W'])
        W.append([dict(zip(pairs,t)) for t in r['W']])
        assert all(x+y+4*z==0 for x,y,z in zip(*r['H']))
    for i in range(0,ng,2):
        a,b=gates[i:i+2]
        for j,k in product(range(2),range(33)):
            assert a['Q'][j][k]+b['Q'][j][k]+2*(a['Q'][2][k]+b['Q'][2][k])==0
    total=0
    for h in product(pairs,repeat=2):
        b=h[0]+h[1]
        v=0
        for j in range(2):
            v+=4*R[j][h[j]]+2*sum(C[j][tuple(sorted((*h[j],z)))] for z in h[1-j])
        prices=[r[0][h[0]]+r[1][h[1]]+sum(r[2][tuple(sorted(e))] for e in product(*h))+g['nu'] for r,g in zip(W,gates)]
        seq=[tuple(sum(t>=z for z in tags)for t in pair)for pair in h]
        for x,y in product(range(7),repeat=2):
            a=tuple(int(t>=2)+int(t>=3)for t in (x,y))
            if same:a=tuple(sorted(a))
            z=sorted((*b,x,y))
            m=max([0]+[i for i,t in enumerate(z,1)if t<i])
            lhs=4*s*sum(t<m for t in b)
            rhs=v
            for i,t in enumerate(a):
                rhs+=(2 if same else 4)*sum(prices[(0 if same else i*2)+k] for k in range(t))
            for j in (0,1):
                for i,t in enumerate(h[j]):
                    if t==6:continue
                    w=(seq[j][1-i],seq[1-j],a)
                    if t:rhs+=u[j][t-1][w]
                    if t<5:rhs-=u[j][t][w]
            if min(b)==6:rhs=0
            assert lhs<=(m or 1)*rhs,(b,x,y,lhs,(m or 1)*rhs)
            total+=1
    return total

def true_row(p,j):
    f=p['truth'][j]
    C=dict(zip(comb(range(7),3),f['C']))
    R=dict(zip(comb(range(7),2),f['R']))
    prices=[2*(C[tuple(sorted((a,b,c)))]+R[tuple(sorted((a,b)))]) for a,b,c in product(range(7),repeat=3)]
    angles=[];caps=[]
    for role in (0,1):
        r=j if role==1 else 2
        for k in range(33):
            t=sum(g['P'][r][k]for g in p['gates'])
            if not role:t-=(1-2*j)*p['JT'][k]
            angles.append(6*t)
        z=[[0]*6 for _ in range(6)]
        for m,k in enumerate(p['tags']):
            for i,v in enumerate(shift(f['cost'][m+(1-role)*len(p['tags'])])):z[i][k-1]=v
        caps.extend(x for a in z for x in a)
    return [*prices,*angles,*caps,2*f['max']]

def gate_row(p,i,j):
    r=p['gates'][i]
    v=[0]*6
    if j<2:
        v=shift(p['truth'][j]['cost'][2*len(p['tags'])+i])
    f=4//len(p['gates'])
    data=[4*x for x in r['W'][j]+r['P'][j]+r['Q'][j]]
    return [*r['bounds'],*data,*[f*x for x in v],4*r['nu'] if j==0 else 0,4*r['M'],4*r['max'][j]]

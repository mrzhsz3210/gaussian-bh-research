"""Build integer potential certificates in a form independent of any LP solver."""
from itertools import combinations_with_replacement as hist, product
from functools import lru_cache

SCALE=600000
def contexts(ss):
    return list(product(*(hist(range(5),s) for s in ss),range(2)))
def anchors(sz,i):
    return tuple(s-int(i==j) for j,s in enumerate(sz))
@lru_cache(None)
def system(sz,i):
    rr=anchors(sz,i)
    ctx=contexts(rr)
    where={x:j for j,x in enumerate(ctx)}
    keys=[(j,v) for j,s in enumerate(rr) if s for v in range(4)]+[(len(sz),0)]
    edges=[]
    for j,x in enumerate(ctx):
        for a,b in enumerate(x[:-1]):
            for pos,t in enumerate(b):
                if t>=4 or (pos+1<len(b) and b[pos+1]==t):continue
                y=list(x)
                y[a]=b[:pos]+(t+1,)+b[pos+1:]
                edges.append((j,where[tuple(y)],keys.index((a,t))))
        if x[-1]:edges.append((j,j-1,len(keys)-1))
    order=sorted(range(len(ctx)),key=lambda j:sum(map(sum,ctx[j][:-1]))-ctx[j][-1])
    edges.sort(key=lambda e:order.index(e[0]))
    return ctx,where,keys,edges
@lru_cache(None)
def checks(sz,g):
    allrows=[]
    for state in contexts(sz):
        truths=sum(state[:-1],())
        if min(truths)==4:continue
        val=0
        for alt in range(5):
            if (alt>(2 if g<=0 else 1))!=state[-1]:continue
            p=truths+(alt,)
            r=max([j for j in range(1,5) if sum(t<j for t in p)>=j]+[0])
            score=SCALE*sum(t<r for t in truths)//max(1,r)
            if g<=0:
                assert sz==(2,1)
                lone=truths[-1]
                if alt>1:score-=(SCALE//2)*(int(lone==0)-int(lone==1))
                if alt>2 and lone==0:score+=(-g)*(SCALE//1000)
            val=max(val,score)
        cells=[]
        for i,b in enumerate(state[:-1]):
            ctx,where,keys,_=system(sz,i)
            for j,k in enumerate(b):
                if k==4:continue
                other=list(state)
                other[i]=b[:j]+b[j+1:]
                node=where[tuple(other)]
                hit=[0]
                for r,(a,t) in enumerate(keys,1):
                    if a==len(sz):hit.extend([r]*state[-1])
                    else:hit.extend([r]*sum(z<=t for z in other[a]))
                cells.append((i,k,node,hit))
        allrows.append((val,state[-1],cells))
    return allrows

def audit(sz,g,cert):
    W,U,nu=cert
    assert len(nu)==len(sz)==len(W)==len(U) and min(nu)>=0
    m=len(sz)
    # Each elementary edge or gate gets two price arrays, depending on correlation sign.
    out={}
    for i,size in enumerate(sz):
        ctx,where,keys,edges=system(sz,i)
        assert len(W[i])==4 and len(U[i])==3
        assert all(len(row)==len(keys)+1 for row in W[i])
        assert all(len(row)==len(ctx) for row in U[i])
        slopes=[[0]*len(keys) for k in range(3)]
        for k,u in enumerate(U[i]):
            for a,b,j in edges:
                assert u[a]>=u[b]
                slopes[k][j]=max(slopes[k][j],u[a]-u[b])
        for r,(j,t) in enumerate(keys):
            e=tuple(sorted((i,j)))
            mult=size*(1 if j==m else sz[j]-int(i==j))
            p=out.setdefault(e,[[0]*(4 if j==m else 16) for v in range(2)])
            for k in range(4):
                for neg in range(2):
                    v=W[i][k][r+1]
                    if neg:
                        if k>0:v+=slopes[k-1][r]
                        if k<3:v-=slopes[k][r]
                    loc=k if j==m else k*4+t
                    p[neg][loc]+=mult*v
                    if k>0:p[neg][loc-(1 if j==m else 4)]-=mult*v
    loss=0
    for val,d,cells in checks(sz,g):
        score=d*sum(nu)
        for i,k,node,hit in cells:
            score+=sum(W[i][k][j] for j in hit)
            if k>0:score+=U[i][k-1][node]
            if k<3:score-=U[i][k][node]
        loss=max(loss,val-score)
    assert loss==0
    constant=sum(s*sum(row[0] for row in part) for s,part in zip(sz,W))
    return constant,out,len(checks(sz,g))

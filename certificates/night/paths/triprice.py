"""Radial price certificate for three inner labels and one external label."""
from pricing import lru_cache,vertices,knots,np,payoffs,comb,Q,mult,g
from itertools import combinations
@lru_cache(None)
def inputs():
    wset=set()
    ratios={0,*knots,*(1/t for t in knots)}
    raw={(Q(1),)}
    from math import lcm
    for _ in range(3):
        raw={tuple(sorted((*w,a*r),reverse=True))for w in raw for a in w for r in ratios if a*r<=1}
    for s in raw:
        D=lcm(*(a.denominator for a in s))
        v=tuple(int(a*D) for a in s)
        for i in range(4):
            wset.add(v[:i]+v[i+1:]+(v[i],))
    W=np.array(sorted(wset),np.int64)
    assert len(raw)==3729 and len(W)==14301 and W.max()<=1000
    U=np.array([int(t*60)for t in knots],np.int64)
    def phi(i,j):
        x=W[:,i,None];y=W[:,j,None]
        return np.minimum(60*np.minimum(x,y),U*np.maximum(x,y))
    def anti(i):
        x=W[:,i,None];y=W[:,3,None]
        return np.minimum(60*x,U[:-1]*y)-np.minimum(60*y,U[:-1]*x)
    P=np.c_[60*W[:,:3].sum(1),60*W[:,3],sum(phi(i,j)for i,j in combinations(range(3),2)),sum(phi(i,3)for i in range(3)),sum(anti(i)for i in range(3))]
    assert P.shape==(14301,37) and abs(P).max()<=180000
    t=(W[:,:,None]*np.arange(1,7)).reshape(-1,24)
    order=t.argsort(1)
    width=np.diff(np.take_along_axis(t,order,axis=1),axis=1,prepend=0)
    digit=7**(order//6)
    codes=np.cumsum(digit,axis=1)-digit
    return P,codes,width
@lru_cache(None)
def components():
    v,x,y,t,z=payoffs()
    # split the second pair's sum to retain a distinguished fourth label
    ranks=np.arange(1,7)
    choices=np.array(list(comb(range(7,1,-1),2)))
    alt=(choices[:,:,None]<=ranks).sum(1)
    one=(np.arange(1,8)[:,None]<=ranks)
    count=((alt[None,:,:]+one[:,None,:])>=ranks)
    r=np.max(ranks*count,axis=2)
    single=np.take_along_axis(np.c_[np.zeros(7,np.int64),one],r,axis=1)*(60//np.maximum(r,1))
    out=2*single[np.arange(2401)//343]
    return 3*v,x+t-out,out,60*(choices.min(1)>3)
@lru_cache(None)
def maximum(a,b,u):
    P,codes,width=inputs()
    assert all(type(x)is int and 0<=x<=16 for x in (a,b,u))
    v,f,h,g0=components()
    r=v-a*f-b*h-u*g0
    assert abs(r).max()<=12000
    tab=np.zeros((len(P),21),np.int64)
    for k in range(24):
        tab+=r[codes[:,k]]*width[:,k,None]
        j=0
        for p in range(6):
            end=j+6-p
            tab[:,j:end]=np.maximum.accumulate(tab[:,j:end],axis=1)
            if p:tab[:,j:end]=np.maximum(tab[:,j:end],tab[:,j-(6-p):j])
            j=end
    return tab[:,-1]-(24-2*a)*P[:,0]-(24-2*b)*P[:,1]
def check(p,q,repair=False):
    assert len(q)==37 and all(type(x)is int and abs(x)<3*10**7 for x in q)
    P=inputs()[0]
    v=np.array(q,np.int64)
    lhs=mult*maximum(*p)
    if repair:
        gap=lhs-24*(P@v)
        v[:2]+=max(0,int(np.max(-((-gap)//(24*(P[:,0]+P[:,1]))))))
    assert np.max(abs(v))<3*10**7 and np.max(lhs-24*(P@v))<=0
    return list(map(int,v))
def cost(z,l,h,q,r):
    def score(j,d):
        c={u:Q(z[j+i],mult) for i,u in enumerate(knots)}
        assert all(v<=0 or u==1 for u,v in c.items())
        if d==1000:return 0
        return int((mult*g(c,Q(d,20))).upper().ceil().unique_fmpz())
    return 3*z[0]+z[1]+3*max(score(2,l),score(2,h))+3*max(score(14,q),score(14,r))


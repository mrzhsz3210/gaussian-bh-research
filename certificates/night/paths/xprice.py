"""Rank-three obstruction as an additional path charge, in multiples of 1/8."""
from pricing import vertices,payoffs,comb,mult,np,lru_cache,price
@lru_cache(None)
def maximum(a,b,c,d,u):
    assert all(type(x)is int and 0<=x<=6 for x in (a,b,c,d))
    assert type(u)is int and 0<=u<=16
    P,codes,width=vertices()
    v,x,y,t,z=payoffs()
    wait=np.array([min(r)>3 for r in comb(range(7,1,-1),2)],np.int64)
    r=v-a*x-b*y-c*t-d*z-20*u*wait
    assert abs(r).max()<=5000
    table=np.zeros((len(codes),21),np.int64)
    for k in range(24):
        table+=r[codes[:,k]]*width[:,k,None]
        j=0
        for p in range(6):
            end=j+6-p
            table[:,j:end]=np.maximum.accumulate(table[:,j:end],axis=1)
            if p:table[:,j:end]=np.maximum(table[:,j:end],table[:,j-(6-p):j])
            j=end
    return table[:,-1]-(8-2*a-2*b)*P[:,0]-(8-2*c-2*d)*P[:,1]
def check(p,q,repair=False):
    a,b,c,d,u=p
    if u==0:return price(a,b,q,repair,c,d)
    assert len(q)==49 and all(type(x)is int and abs(x)<30000000 for x in q)
    P=vertices()[0]
    v=np.array(q,np.int64)
    lhs=mult*maximum(*p)
    if repair:
        gap=lhs-8*(P@v)
        v[:2]+=max(0,int(np.max(-((-gap)//(8*(P[:,0]+P[:,1]))))))
    assert np.max(abs(v))<30000000 and np.max(lhs-8*(P@v))<=0
    return list(map(int,v))

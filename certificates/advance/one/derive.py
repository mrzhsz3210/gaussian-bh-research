"""Search only. All output is independently checked by the integer verifiers."""
from fit import singles
from probe import *
from pathlib import Path
import sys
scale=60000
def margins(n):
    G=allowed(n)
    G=G[G[:,0]>=n//4]
    p=np.arange(1,6)*.01
    T=np.concatenate([stats(table(g/n,[p,p,p],n=40)) for g in np.array_split(G,10)])
    return T*100,np.cos(np.pi*G/n).mean(1)
def dual(data,l,r,eps=0.00002):
    n=160
    E,ang=data
    vals=np.unique(np.r_[l,r,np.arange(l,min(.12,r),.0005),np.arange(max(l,.12),min(.3,r),.0025),np.arange(max(l,.30),r,.01)])
    vals=vals[(vals>=l)&(vals<=r)]
    S=singles(n,np.arange(1,6)*.01,vals[(vals>0)&(vals<1)])
    S=S[:,int(l>0):S.shape[1]-int(r<1)]
    t=np.repeat(np.arange(n+1)/n,S.shape[1])
    S=S.reshape(-1,6)*100
    m=np.arange(1,41)/40
    first=np.c_[-np.tile(B,(2,1)),-np.vstack([D*0,D])]
    one=np.column_stack([E,np.zeros((len(E),6))])
    two=np.column_stack([np.zeros((len(S),56)),S])
    X=sp.bmat([[first,None,None,None],
            [one,np.tile(ang[:,None],(1,len(m))),None,np.column_stack([-np.ones(len(E)),np.zeros(len(E))])],
            [two,-np.outer(np.cos(np.pi*t),8*m/3),-np.array(t<.125,dtype=float)[:,None],np.column_stack([np.zeros(len(S)),-np.ones(len(S))])]],format='csr')
    b=np.r_[-act,-off,np.zeros(len(E)+len(S))]
    obj=np.r_[np.zeros(62),(1+4*m*m)/3,.25,1,1]
    # penalize total mixed differences to improve interval accuracy
    fac=list(comb(range(6),3))
    L=np.array([fac.index(tuple(sorted(x))) for x in np.ndindex(6,6,6)]).reshape(6,6,6)
    Y=np.eye(56)[L]
    for axis in range(3):Y=np.diff(Y,axis=axis)
    Y=Y.reshape(-1,56)
    Y=np.unique(Y,axis=0)
    count=len(Y)
    Y=sp.hstack([Y,sp.csr_matrix((count,len(obj)-56))])
    X=sp.bmat([[X,None],[Y,-sp.eye(count)],[-Y,-sp.eye(count)]],format='csr')
    obj=np.r_[obj,np.ones(count)*eps]
    b=np.r_[b,np.zeros(2*count)]
    res=linprog(obj,A_ub=X,b_ub=b,bounds=[(-4,4)]*55+[(0,0)]+[(-4,4)]*6+[(0,None)]*(len(m)+1)+[(None,None)]*2+[(0,None)]*count)
    if not res.success:raise ValueError(res.message)
    x=res.x*scale
    q=np.ceil(x[:56]-1e-6).astype(np.int64)
    y=np.ceil(x[56:62]-1e-6).astype(np.int64)
    a,b=x[62:62+len(m)].sum(),x[62:62+len(m)]@(8*m/3)
    L,M,R=round(a/100),round(b),round(x[62+len(m)])
    if L==0:M=0
    firstMax=np.max(E@q+ang*L*100)
    secondMax=np.max(S@y-np.cos(np.pi*t)*M-(t<.125)*R)
    correction=100*L/3+(3*M**2/(1600*L) if L else 0)+R/4
    score=firstMax+secondMax+correction
    gap=scale*5-score
    print(l,r,round(score/scale,6),'remainder',round(gap),'triple',round(firstMax),'gate',round(secondMax),'s',y.tolist(),'LMR',L,M,R,'diff',round(sum(x[-count:])/scale,1),flush=True)
    return [*q,L,int(firstMax+.68*gap)],[round(l*1e6),round(r*1e6),*y,M,R,int(secondMax+.31*gap)]
D=vectors(1)[1]
if __name__=='__main__':
    data=margins(32)
    c=[0,.0175,.0275,.035,.0425,.055,.0725,.10,.20,1]
    rows=[dual(data,l,r) for l,r in zip(c,c[1:])]
    for name,values in zip(['prices','gates'],zip(*rows)):
        Path(name+'.txt').write_text(str(len(values))+'\n'+''.join(' '.join(map(str,row))+'\n' for row in values),encoding='utf8')

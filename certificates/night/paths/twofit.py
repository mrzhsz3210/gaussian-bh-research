from envelopes import *
@lru_cache(None)
def fit_pair(t):
    V,w,idx,P,ord=setup()
    best=np.zeros((len(V),21))
    a,b,c,d=t
    A=a*pay(1)/4+b*pay(2)/8
    B=c*pay(1)/4+d*pay(2)/8
    for k in range(24):
        i,j,l,m=ord[:,k].T-1
        best+=w[:,k,None]*(fdp[idx[:,k]]-A[i]-A[j]-B[l]-B[m])
        lo=0
        for u in range(6):
            hi=lo+6-u
            best[:,lo:hi]=np.maximum.accumulate(best[:,lo:hi],axis=1)
            if u:best[:,lo:hi]=np.maximum(best[:,lo:hi],best[:,lo-(6-u):lo])
            lo=hi
    return best[:,-1]-V[:,:2].sum(1)*(1-(a+b)/4)-V[:,2:].sum(1)*(1-(c+d)/4)

def optimize(m,p,Q1,Q2,D):
    obj=np.r_[2.,2.,np.zeros(47),1,1,4]
    bounds=[(-6,6)]*2+([(-15,0)]*11+[(-15,15)])*3+[(-10,10)]*11+[(None,None)]*3
    expected=[]
    for j,G in enumerate((Q1,Q2,D)):
        for d in G:
            row=np.zeros(52)
            row[2+j*12:14+j*12]=B(d)
            row[49+j]=-1
            expected.append(row)
    use=m.copy()
    P=setup()[3]
    for n in range(150):
        a=linprog(obj,A_ub=np.vstack([expected,np.c_[-P[use],np.zeros((len(use),3))]]),
            b_ub=np.r_[np.zeros(len(expected)),-p[use]],bounds=bounds)
        if not a.success:raise ArithmeticError(a.message)
        err=p-P@a.x[:49]
        if err.max()<1e-7:return a.fun,a.x[:49],use
        use=np.unique(np.r_[use,err.argsort()[-22:]])
    raise ArithmeticError
if __name__=='__main__':
    cases=[((0,.3),(1,1.5),(3.5,30)),((.6,1),(1.5,2.2),(3.5,30)),
       ((1,1.5),(1.5,2.2),(2.75,30)),((1.5,2.2),(1.5,2.2),(2.75,30)),
       ((1.5,2.2),(2.2,2.75),(2.75,30)),((1.5,2.2),(2.2,2.75),(2.2,30))]
    plans=[(0,0),(1,0),(2,0),(3,0),(4,0),(0,4),(2,2),(3,2),(3,3),(4,2),(4,4)]
    for a,b in plans:
        for c,d in [(a,b),(4,0),(2,0),(3,2)]:
            p=fit_pair((a,b,c,d))
            m=np.arange(0,len(p),400)
            out=[]
            for case in cases:
                y,v,m=optimize(m,p,*case)
                out.append(2-y)
            print(a,b,c,d,np.round(out,4),flush=True)


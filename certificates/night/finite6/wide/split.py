from design import *
S=24000
X,Y,_,loss=payoff(5,[2,3])
base=np.c_[np.tile(X,(3,1)),np.vstack((Y*0,Y,Y)),np.vstack((Y*0,Y*0,Y))]
def solve(data,cut,low,high,a,b,eps=.0001,share=True,n=32):
    g,T,H,Z,levels=data
    T=T[g[:,0]>=cut];g=g[g[:,0]>=cut]
    Z=Z[:,H[:,0]>=cut];H=H[H[:,0]>=cut]
    Z2=Z[(levels>=low)&(levels<=high)].reshape(-1,28)
    Z3=Z[(levels>=a)&(levels<=b)].reshape(-1,28)
    x,y,z=np.cos(np.pi*H/n).T
    u=y.clip(0)**2;v=z.clip(0)**2
    M=((1-y*y)*u*u+(1-z*z)*v*v)/2+4*u*v*(x-y*z)
    knots=np.r_[np.arange(cut,n//2),np.arange(n//2,n+1,4)]
    altknots=np.r_[np.arange(0,n//2),np.arange(n//2,n+1,4)] if share else np.array([0,n])
    D=index(H[:,0],knots)
    E=index(g,knots).mean(axis=1)
    A=index(H[:,1:],altknots).mean(axis=1)
    d1=len(knots)
    d2=len(altknots)
    width=140+2*d1+d2+5
    reg=block_diag(mixing(3),mixing(2),mixing(2))
    nr=len(reg)
    norm=sp.csr_matrix(np.c_[reg,np.zeros((nr,width-140))])
    fixed=sp.bmat([[sp.csr_matrix(np.c_[-base,np.zeros((len(base),width-140))]),sp.csr_matrix((len(base),nr))],
                [norm,-sp.eye(nr)],[-norm,-sp.eye(nr)]],format='csr')
    bounds=[(-4,4)]*83+[(0,0)]+[(-6,6)]*56+([(0,0)]+[(-4,4)]*(d1-1))*2
    bounds+=([(0,0)]+[(-4,4)]*(d2-1) if share else [(0,0)]*d2)+[(0,10)]*2+[(None,None)]*3+[(0,None)]*nr
    cost=np.r_[np.zeros(width-3),np.ones(3),np.full(nr,eps)]
    selected=[set(np.linspace(0,len(V)-1,300,dtype=int)) for V in (T,Z2,Z3)]
    def score(w):
        f,w2,w3,p2,p3,q=np.split(w[:width-5],[84,112,140,140+d1,140+2*d1])
        return (T@f-E@(p2+p3),
           ((Z2@w2).reshape(-1,len(H))+D@p2+A@q+M*w[width-5]).ravel(),
           ((Z3@w3).reshape(-1,len(H))+D@p3-A@q+M*w[width-4]).ravel())
    for iteration in range(50):
        m,i,j=(np.array(sorted(z)) for z in selected)
        p2=i%len(H);p3=j%len(H)
        rows=np.vstack((
            np.c_[T[m],np.zeros((len(m),56)),-E[m],-E[m],np.zeros((len(m),d2+2)),-np.ones(len(m)),np.zeros((len(m),2))],
            np.c_[np.zeros((len(i),84)),Z2[i],np.zeros((len(i),28)),D[p2],np.zeros((len(i),d1)),A[p2],M[p2],np.zeros((len(i),2)),-np.ones(len(i)),np.zeros(len(i))],
            np.c_[np.zeros((len(j),112)),Z3[j],np.zeros((len(j),d1)),D[p3],-A[p3],np.zeros(len(j)),M[p3],np.zeros((len(j),2)),-np.ones(len(j))]))
        constraint=sp.vstack([fixed,sp.hstack([sp.csr_matrix(rows),sp.csr_matrix((len(rows),nr))])],format='csr')
        sol=linprog(cost,A_ub=constraint,b_ub=np.r_[-loss,np.zeros(constraint.shape[0]-len(loss))],bounds=bounds,options={'threads':1})
        if not sol.success:raise ValueError(sol.message)
        ok=True
        for adj,amount,used in zip(score(sol.x),sol.x[width-3:width],selected):
            if adj.max()>amount+1e-6:
                used.update(np.argsort(adj)[-80:]);ok=False
        if ok:break
    else:raise ValueError('slow')
    c=np.r_[np.ceil(sol.x[:140]*S-1e-6),np.rint(sol.x[140:width]*S)].astype(int)
    F,W2,W3,P2,P3,Q=np.split(c[:width-5],[84,112,140,140+d1,140+2*d1])
    target=[round(t.max()) for t in score(c)]
    print(cut,low,high,a,b,share,'score',round(sum(target)/S,6),'norm',np.round([np.sum(np.abs(mixing(t)@v))/S for t,v in [(3,F),(2,W2),(2,W3)]],1),'target',target,'K',c[width-5:width-3],'iter',iteration+1,flush=True)
    return c,target,knots,altknots

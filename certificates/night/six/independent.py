"""Exact sorted vertices and all relabellings for six independently priced pairs."""
from verify import Q,here,require,scale
from two import grid
from scan import pair,edges
from math import lcm
from itertools import permutations,product,combinations
from functools import lru_cache
import numpy as np

den0=1000000
knots=sorted({Q(i,j) for i,j in product(range(1,7),repeat=2) if i<=j})
perms=list(permutations(range(4)))
sign=np.array([[1 if p[i]<p[j]else -1 for i,j in edges]for p in perms],dtype=np.int64)
order=np.array([[edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges]
                for p in perms],dtype=np.int64)

def radial(repeat,weight=0,center=0,overlap=0,balance=None):
    if balance is not None:require(not weight and not center and 0<=overlap<=20 and 0<=balance<=4 and 1<=-repeat<=12 and 2*balance<=-repeat)
    else:require(not overlap)
    require(not center or (-4<=repeat<0 and 0<center<=20))
    require(not weight or (not repeat and 0<weight<=100))
    K,states,updates=grid(4,2,0)
    points={(Q(1),)}
    factors=set(knots)|{1/t for t in knots}|{Q(0)}
    for _ in range(3):
        points={tuple(sorted((*x,i*t),reverse=True))for x in points for i in x for t in factors if i*t<=1}
    @lru_cache(None)
    def rates(ind,chosen):
        def payoff(t,state):
            for r in range(K,0,-1):
                k=sum(i<=r for i in t)
                if k+sum(i<=r for i in state)>=r:return 60*k//r
            return 0
        if balance is not None:
            return [24*payoff(ind,p)-60*overlap*(min(p)>3)+sum((-6*balance if i in chosen else 2*repeat)*payoff((t,),p)
                    for i,t in enumerate(ind)) for p in states]
        if weight:
            return [100*payoff(ind,p)-weight*sum(payoff((t,),p)for t in ind)for p in states]
        if not repeat:return [payoff(ind,p) for p in states]
        if center:
            return [8*payoff(ind,p)+sum(-center*payoff((t,t),p) if i in chosen else 2*repeat*payoff((t,),p)
                    for i,t in enumerate(ind))for p in states]
        if repeat<0:
            return [4*payoff(ind,p)+repeat*sum(payoff((t,),p) for i,t in enumerate(ind) if i not in chosen) for p in states]
        return [8*payoff(ind,p)-repeat*sum(payoff((t,t),p) if i in chosen else 2*payoff((t,),p)
                  for i,t in enumerate(ind))for p in states]

    def score(w,chosen):
        cuts=sorted((q*t,i)for q in range(1,K+1)for i,t in enumerate(w))
        path=[0]*len(states)
        ind=[1]*4
        left=0
        for right,k in cuts:
            if right>left:
                path=[u+(right-left)*v for u,v in zip(path,rates(tuple(ind),chosen))]
                for i,j in updates:
                    if path[j]>path[i]:path[i]=path[j]
            left=right
            ind[k]+=1
        if balance is not None:return path[-1]-(2640+220*repeat)*sum(w)+(220*repeat+660*balance)*sum(w[i] for i in chosen)
        if weight:return path[-1]-110*(100-weight)*sum(w)
        if not repeat:return path[-1]-110*sum(w)
        if center:return path[-1]-(880+220*repeat)*sum(w)+(120*center+220*repeat)*sum(w[i] for i in chosen)
        if repeat<0:return path[-1]-(440+110*repeat)*sum(w)+110*repeat*sum(w[i]for i in chosen)
        return path[-1]-(880-220*repeat)*sum(w)-100*repeat*sum(w[i]for i in chosen)
    mark=2 if repeat>0 else 1
    choices=list(combinations(range(4),mark)) if repeat else [()]
    tags=[choices.index(tuple(i for i in range(4)if p[i]<mark)) if repeat else 0 for p in perms]
    mat=[]
    val=[]
    for x in sorted(points):
        den=lcm(*(t.denominator for t in x))
        require(den<=1000)
        w=[int(t*den) for t in x]
        val.append([score(w,q)for q in choices])
        mat.append([[min(60*w[j],int(60*u)*w[i]) for u in knots] for i,j in edges])
    print("PASS sorted vertices",len(points),"permutations",len(order))
    z=np.array(mat,dtype=np.int64)
    excess=z[:,:,:-1]-(z[:,:,-1:]//60)*np.array([int(60*u)for u in knots[:-1]],dtype=np.int64)
    return np.concatenate((z,excess),axis=2).reshape(-1,138),np.array(val,dtype=np.int64)[:,tags]

def path_check(rows,repeat=False,weight=0,center=0,overlap=0,balance=None):
    require(np.max(np.abs(rows))<=10*den0 and np.max(rows[:,:,:11])<=0)
    mat,val=radial(repeat,weight,center,overlap,balance)
    for i,c in enumerate(rows):
        z=c[order]
        z[:,:,12:]*=sign[:,:,None]
        gap=(24 if balance is not None else 100 if weight else 8 if (repeat>0 or center) else 4 if repeat<0 else 1)*(mat@z.reshape(len(order),-1).T)-den0*val
        if gap.min()<0:raise ArithmeticError((i,gap.min()))
    print("PASS asymmetric rows",len(rows))

def pricing(rows):
    @lru_cache(None)
    def price(z):
        return pair({u:Q(int(x),den0)for x,u in zip(z,knots) if x})
    return np.array([[price(tuple(z))for z in c]for c in rows],dtype=np.int64)

def margins(v,pattern,tables):
    flat=v[:,order].reshape(-1,6)
    if pattern:
        u=np.zeros((9,9,9),dtype=np.int64)
        entries=np.loadtxt(here/'duo_bounds.csv',dtype=np.int64,delimiter=',')
        for i,j,k,w in entries:u[i,j,k]=u[j,i,k]=w
        require(0<u.min() and u.max()<4*scale)
        _,b,c,d,e,f=flat.T
        base=3*pattern*(u[b,c,f]+u[d,e,f])+(32-10*pattern)*scale
    else:
        base=32*scale
    gap=np.full(len(flat),10**10,dtype=np.int64)
    for t in tables:
        cost=sum(t[i,flat[:,i]]for i in range(6))
        gap=np.minimum(gap,24*cost+base)
    return gap.reshape(len(v),-1).min(1)

def load(path):
    return np.loadtxt(here/path,dtype=np.int64,delimiter=',').reshape(-1,6,23)

def verify_all():
    r=np.loadtxt(here/'remaining.csv',dtype=np.int64,delimiter=',',skiprows=1)
    require(len(r)==2351 and r.shape[1]==6 and r.min()>=0 and r.max()<=8)
    for repeat,path in [(0,'coefficients.csv'),(4,'duo.csv'),(3,'mu3.csv'),(2,'mu2.csv')]:
        rows=load(path)
        path_check(rows,repeat)
        g=margins(r,repeat,pricing(rows[:,:,:12]))
        print("PASS",path,"excluded",int(sum(g<0)),"largest upper margin",g[g<0].max(),"/",24*scale)
        r=r[g>=0]
    print("open",len(r),"grouped by shortest distance",np.bincount(r[:,0]))
    data="12,13,14,23,24,34\n"+"".join(",".join(map(str,q))+"\n"for q in r)
    path=here/"uncleared.csv"
    if path.exists():require(path.read_text(encoding="ascii")==data)
    else:path.write_text(data,encoding="ascii")

if __name__=='__main__':
    verify_all()

"""Integer interval prices and geometry profiles for the center certificate."""
from independent import order,knots,Q,path_check,here,require,scale
from itertools import combinations,permutations
from chamber import g
from scan import bounds
import numpy as np

cuts=(0,6,12,16,20,23,26,28,30,33,36,38,40,42,44,47,50,53,55,58,62,66,70,75,80,85,90,5000)
thresholds=(30,36,40,44,50,55,62,70,80,90)
second_grid=(38,42,47,53,58,66,75)
combined=tuple(sorted(thresholds+second_grid))
index=np.searchsorted(cuts,bounds+(5000,))
radius=np.searchsorted(thresholds,cuts,side="right")
triangles=np.array([[0,1,3],[0,2,4],[1,2,5],[3,4,5]],dtype=np.int64)

def merge(tab,extra):
    # Index zero maps to a separate unconditional upper bound below a grid's first distance.
    def expand(a,levels):
        n=len(levels)
        require(a.shape==(121,n,n,n))
        q=np.full((121,n+1,n+1,n+1),2500000,dtype=np.int64)
        q[:,1:,1:,1:]=a
        ix=np.searchsorted(levels,combined,side='right')
        return q[np.ix_(np.arange(121),ix,ix,ix)]
    return np.minimum(expand(tab,thresholds),expand(extra,second_grid))

def price(z):
    # Exact pair expectation bounds at finite cutpoints. The final index means infinity.
    s=10**9
    lo=np.zeros((12,len(cuts)),dtype=np.int64)
    hi=lo.copy()
    for i,u in enumerate(knots):
        for j,d in enumerate(cuts[:-1]):
            q=-s*g({u:Q(-1)},Q(d,20))
            lo[i,j]=int(q.lower().floor().unique_fmpz())
            hi[i,j]=int(q.upper().ceil().unique_fmpz())
    require(lo.min()>=-1 and hi.max()<=s+1 and np.max(hi-lo)<=2)
    require(np.max(abs(z))<=10**7 and z[:,:,:11].max()<=0)
    a=z[:,:,:12]
    return -((-(np.maximum(a,0)@hi+np.minimum(a,0)@lo))//s)

def allowed(l,h):
    # Triangle and Ptolemy necessary inequalities.
    l=np.asarray(cuts)[l]
    h=np.asarray(cuts)[h]
    tri=h[:,triangles].sum(2)
    ok=np.all(l[:,triangles]+h[:,triangles]<=tri[:,:,None],axis=(1,2))
    p=l[:,:3]*l[:,5:2:-1]
    q=h[:,:3]*h[:,5:2:-1]
    return ok&np.all(p+q<=q.sum(1,keepdims=True),axis=1)

class Envelope:
    def __init__(self,tab,prices):
        self.prices=sorted(prices,key=lambda p:p[:-1])
        self.uk=np.array([p[:-1]for p in self.prices],dtype=np.int64)
        self.group=np.r_[0,np.where(np.any(np.diff(self.uk,axis=0),axis=1))[0]+1]
        self.z=np.array([p[-1]for p in self.prices])
        self.charges=price(self.z)
        n=len(tab[0])
        self.level=np.searchsorted(combined if n==len(combined) else thresholds,cuts,side='right')
        self.tab=np.full((len(tab),n+1,n+1,n+1),2500000,dtype=np.int64)
        self.tab[:,1:,1:,1:]=tab
        require(np.all(tab>=0) and np.all(tab<=2500000))
        require(np.array_equal(tab,tab.swapaxes(1,2)) and np.array_equal(tab,tab.swapaxes(2,3)))
        self.ub=(np.arange(len(tab))+1)*10000
        if self.uk.shape[1]==3:self.ub=np.r_[5000*np.arange(1,121),8000000]

    def batch(self,l,h):
        n=len(l)
        a=l[:,order].reshape(-1,6)
        b=h[:,order].reshape(-1,6)
        cost=np.zeros((len(self.z),len(a)),dtype=np.int64)
        for i in range(6):
            p=self.charges[:,i]
            cost+=np.maximum(p[:,a[:,i]],p[:,b[:,i]])
        by=cost.reshape(len(self.z),n,4,6).min(3)
        value=np.minimum.reduceat(by,self.group,axis=0)
        ids=self.level[a[::6,3:]].reshape(n,4,3)
        base=self.tab[:,ids[:,:,0],ids[:,:,1],ids[:,:,2]]
        best=np.full(base.shape,10**12,dtype=np.int64)
        total=base.sum(2,keepdims=True)
        for j,row in enumerate(self.uk[self.group]):
            if len(row)==2:
                u,k=row
                g=6*k*base+(32-15*k)*scale
            else:
                u,k,b=row
                g=2*(k-2*b)*base+2*b*(total-base)+(32-5*(b+k))*scale
            g=g+3*u*self.ub[:,None,None]+24*value[j]
            best=np.minimum(best,g)
        return best.min(2).max(0)

    def evaluate(self,l,h):
        return np.concatenate([self.batch(l[i:i+48],h[i:i+48]) for i in range(0,len(l),48)])

def split(env,r,limit=512,verbose=False):
    queues=[[(index[t],index[t+1])]for t in r]
    passed=np.ones(len(r),dtype=bool)
    done=[]
    for depth in range(limit):
        active=np.array([j for j,q in enumerate(queues)if q],dtype=np.int64)
        if not len(active):break
        jobs=[queues[j].pop() for j in active]
        lo,hi=map(np.stack,zip(*jobs))
        live=allowed(lo,hi)
        active,lo,hi=active[live],lo[live],hi[live]
        if not len(active):continue
        gap=env.evaluate(lo,hi)
        ok=gap<0
        done.append((active[ok],lo[ok],hi[ok]))
        if verbose and depth%25==0:
            print('round',depth,'active',len(gap),'checked',sum(ok),'out',sum(~passed),flush=True)
        for j,l,h in zip(active[~ok],lo[~ok],hi[~ok]):
            k=int(np.argmax(h-l))
            if h[k]-l[k]<=1:
                passed[j]=False
                queues[j].clear()
                continue
            a,b=l.copy(),h.copy()
            a[k]=b[k]=(l[k]+h[k])//2
            queues[j].extend([(l,b),(a,h)])
    passed[np.array([bool(q)for q in queues])]=False
    c,l,h=(np.concatenate(z)for z in zip(*done))
    return passed,l[passed[c]],h[passed[c]]

def direct(env,lo,hi,hub):
    # No grouping by the centre label or the multipliers here.
    pair=list(combinations(range(4),2))
    best=np.full((len(env.tab),len(lo)),10**13,dtype=np.int64)
    rad=env.level[lo]
    for perm in permutations(range(4)):
        p=[pair.index(tuple(sorted((perm[i],perm[j])))) for i,j in pair]
        coeff=sum(np.maximum(env.charges[:,j,lo[:,i]],env.charges[:,j,hi[:,i]]) for j,i in enumerate(p))
        profile=[]
        for a in range(4):
            b,c,d=[p[i]for i,e in enumerate(pair)if a not in e]
            profile.append(env.tab[:,rad[:,b],rad[:,c],rad[:,d]])
        for i,params in enumerate(env.uk):
            if hub:
                u,k=params
                v=(32-15*k)*10**6+6*k*profile[0]
            else:
                u,k,b=params
                v=(32-5*(b+k))*10**6+2*(k-2*b)*profile[0]+2*b*sum(profile[1:])
            v+=3*u*env.ub[:,None]+24*coeff[i]
            np.minimum(best,v,out=best)
    return best.max(0)

def check(tab,kind):
    require(kind in ("hub","state"))
    center=kind=="hub"
    require(len(tab)==(117 if center else 121))
    source="after_single.csv" if center else "after_x.csv"
    r=np.loadtxt(here/"../paths"/source,dtype=np.int64,delimiter=",",skiprows=1)
    require(len(r)==(551 if center else 318) and 0<=r.min() and r.max()<=8)
    a=np.loadtxt(here/f"{kind}prices.csv",dtype=np.int64,delimiter=",")
    require(a.shape[1]==(140 if center else 141))
    params=a[:,:-138]
    z=a[:,-138:].reshape(-1,6,23)
    for row in sorted(set(tuple(map(int,p)) for p in params)):
        tag=np.all(params==row,axis=1)
        if center:
            u,k=row
            require(0<=u<=20 and 1<=k<=4)
            print('center',u,'/4 leaves',k,'/4')
            path_check(z[tag],-k,center=u)
        else:
            u,k,b=row
            require(0<=u<=20 and 0<=b<=4 and 1<=k<=12 and 2*b<=k)
            print('rank 3 fee',u,'/8 singleton',b,'/4 leaves',k,'/12')
            path_check(z[tag],-k,overlap=u,balance=b)
    env=Envelope(tab,[(*p,v)for p,v in zip(params,z)])
    passed,l,h=split(env,r)
    margin=env.evaluate(l,h)
    require(margin.max()<0)
    require(np.array_equal(margin,direct(env,l,h,center)))
    print('PASS direct comparison over all 24 labellings')
    print("PASS",len(z),"rows",len(l),"verified subboxes",sum(passed),"excluded",
          "largest upper margin",margin.max(),"/",24*scale)
    rest=r[~passed]
    data="12,13,14,23,24,34\n"+"".join(",".join(map(str,t))+"\n"for t in rest)
    path=here/f"after_{kind}.csv"
    if path.exists():require(path.read_text(encoding="ascii")==data)
    else:path.write_text(data,encoding="ascii")
    print("remaining",len(rest),np.bincount(rest[:,0]))

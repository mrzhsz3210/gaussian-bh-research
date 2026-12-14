"""Explore stochastic order of conditional histograms. Floats, never a certificate."""
from itertools import combinations_with_replacement as comb,product
from functools import lru_cache
import numpy as np
from scipy import sparse as sp
from scipy.optimize import linprog
from scipy.special import ndtri,ndtr,roots_legendre

def joint(h,x,y,a):
    """F(x h, y h, cos a)/h, a in radians, or Husler-Reiss distances at h=0."""
    x=np.asarray(x,float)[None,:,None,None]
    y=np.asarray(y,float)[None,None,:,None]
    a=np.asarray(a,float)[:,None,None,None]
    if h==0:
        v=np.maximum(a,1e-14)
        return (x*ndtr(np.log(y/x)/v-v/2)+y*ndtr(np.log(x/y)/v-v/2))[...,0]
    z=ndtri(x*h)
    w=ndtri(np.clip(y*h,1e-300,1-1e-15))
    s,t=roots_legendre(48)
    b=(a-np.pi/2)*.5
    c=-np.sin(b*(s+1))
    val=(h*x*y)[...,0]-b[...,0]*(np.exp(-((z+w)**2)/(4*(1+c))-((z-w)**2)/(4*(1-c))-np.log(h))@t)/(2*np.pi)
    val=np.where(a[...,0]<1e-9,np.minimum(x,y)[...,0],val)
    val=np.where(a[...,0]>np.pi-1e-9,np.maximum(0,x+y-1/h)[...,0],val)
    return np.maximum(0,np.minimum(val,np.minimum(x,y)[...,0]))

def score(b,d):
    ranks=np.arange(1,5)
    J=np.max((b<=ranks)*ranks,axis=1)
    active=J/(J+1)
    off=(b<ranks).any(1)
    return np.concatenate([np.where(J>j,active,off) if j<d-1 else np.maximum(off,np.where(J>j,active,0.)) for j in range(d)])

def inc(hist):
    for i,v in enumerate(hist):
        if v==5 or (i+1<len(hist) and hist[i+1]==v): continue
        yield hist[:i]+(v+1,)+hist[i+1:],v

def optimize(cv,eq,ineq,rhs,method='highs-ipm',tm=5):
    res=linprog(-cv,A_eq=eq,b_eq=rhs,A_ub=ineq,b_ub=np.zeros(ineq.shape[0]),method=method,
                options={'time_limit':tm,'primal_feasibility_tolerance':1e-7})
    if not res.success:
        print(res.message,flush=True)
        return None
    return res

from itertools import chain
import time

def hist(sz,d):
    return list(product(*(comb(range(6),k) for k in sz),range(d)))

def replace(entry,i,x):
    return entry[:i]+(x,)+entry[i+1:]

@lru_cache(None)
def rules(sz,d):
    groups=len(sz)
    b=hist(sz,1)[:-1]
    obj=score(np.sort([list(chain(*p[:-1])) for p in b],axis=1),d)
    out=[]
    for i,size in enumerate(sz):
        other=replace(sz,i,size-1)
        ctx=hist(other,d)
        vmap={x:k for k,x in enumerate(ctx)}
        n=len(ctx)
        # edges increasing truth bins, decreasing gate bin
        y=[]
        for k,p in enumerate(b):
            for j,t in enumerate(p[i]):
                if t==5:continue
                m=replace(p,i,p[i][:j]+p[i][j+1:])
                for w in range(d):
                    y.append((t*n+vmap[replace(m,groups,w)],k+w*len(b)))
        a,bx=zip(*y)
        Y=sp.csr_matrix((np.full(len(a),1/size),(a,bx)),shape=(5*n,len(obj)))
        keys=[(j,th) for j,r in enumerate(other) if r for th in range(5)]+[(groups,th) for th in range(d-1)]
        R=[]
        edges=[]
        for k,p in enumerate(ctx):
            R.append([1]+[sum(x<=u for x in p[j])/other[j] if j<groups else int(p[j]>u) for j,u in keys])
            for j in range(groups):
                for w,t in inc(p[j]): edges.append((k,vmap[replace(p,j,w)],keys.index((j,t))))
            if p[-1]:
                edges.append((k,vmap[replace(p,groups,p[-1]-1)],keys.index((groups,p[-1]-1))))
        e,f,g=map(np.array,zip(*edges))
        ne=len(e)
        I=sp.csr_matrix((np.r_[np.ones(ne),-np.ones(ne)],(np.r_[e,f],np.tile(np.arange(ne),2))),shape=(n,ne))
        G=sp.csr_matrix((np.ones(ne),(g,np.arange(ne))),shape=(len(keys),ne))
        S=sp.kron(sp.eye(5),sp.csr_matrix(np.array(R).T),format='csr')@Y
        H=sp.kron(sp.diags([-1.,1.],[0,1],shape=(4,5)),sp.eye(n),format='csr')@Y
        out.append((Y,S,H,sp.kron(sp.eye(4),I),sp.kron(sp.eye(4),G),keys))
    return obj,out

def mills(h):
    return h*np.sqrt(2*np.pi)*np.exp(ndtri(h)**2/2) if h else 0.

def grid(h,step):
    m=mills(h)
    top=np.pi/m if m else 10.
    v=np.unique(np.round(np.clip(np.r_[np.arange(0,min(4.,top),step),np.arange(4,min(8.,top),step*2),np.linspace(min(top,8),top,7),top/2,top],0,top),10))
    return v*(m if m else 1.)

def truths(h,bounds,step):
    m=mills(h)
    low,high=bounds
    x=grid(h,step)
    l=low*(m or 1.)
    u=min(high*(m or 1.),np.pi if m else 10.)
    x=np.unique(np.r_[x[(x>l)&(x<u)],l,u])
    V=np.diff(joint(h,np.arange(1,6),np.arange(1,6),x),axis=1,prepend=0)
    return V

def gates(h,bounds,step):
    low,high=bounds
    m=mills(h)
    x=grid(h,step*1.5)
    a=np.r_[.000001,.25,.5,1.,1.5,2.,2.5,3.,3.5,4.,4.5,5.,5.5,6.,7.,8.,10.,12.,16.,24.,32.,48.,64.,100.,500.,1500.]
    if h:
        a=np.r_[a,.2/h,.5/h,.8/h,1/h-np.arange(0,10,.5)]
    b=min(high,1/h if h else 1500.)
    if low>b:return np.empty((0,5,1)),np.empty(0)
    cuts=np.unique(np.clip(np.r_[a,low,b,(low+b)/2],max(low,1e-10),b))
    M=np.diff(joint(h,np.arange(1,6),cuts,x),axis=1,prepend=0)
    M=M.transpose(0,2,1).reshape(-1,5,1)
    return M,np.tile(cuts,len(x))

@lru_cache(None)
def states(sz,gate):
    obj,data=rules(sz,2)
    nx=len(obj)
    bins=np.sort([list(chain(*p[:-1])) for p in hist(sz,1)[:-1]],axis=1)
    ranks=np.arange(1,5)
    J=np.max((bins<=ranks)*ranks,axis=1)
    active=J/(J+1)
    off=(bins<ranks).any(1)
    obj=np.r_[np.where(J>=gate,active,np.maximum(active,off)),np.maximum(off,np.where(J>gate,active,0.))]
    S=sp.vstack([p[1] for p in data])
    H=sp.vstack([p[2] for p in data])
    A=sp.block_diag([p[3] for p in data])
    B=sp.block_diag([p[4] for p in data])
    return obj,S,H,A,B

def fit(sz,gate,V,M,c,tm=20,method='highs-ipm',disp=False,full=False,ordered=False):
    m=len(sz)
    data=rules(sz,2)[1]
    obj,S,H,A,B=states(sz,gate)
    nx=len(obj)
    edges={**V,**{(i,m):M for i in range(m)}}
    index={}
    start=0
    for e,g in edges.items():
        index[e]=slice(start,start+len(g))
        start+=len(g)
    N=start
    mv=[]
    cap=[]
    for i,(*_,keys) in enumerate(data):
        r=np.zeros((5,1+len(keys),N))
        for k,(j,v) in enumerate(keys):
            e=tuple(sorted((i,j)))
            r[:,k+1,index[e]]=edges[e][:,:,v].T
        mv.append(r.reshape(-1,N))
        dx=np.maximum(np.diff(r[:,1:],axis=0),0)
        dx*=np.array([sz[j]-int(i==j) if j<m else 1 for j,v in keys])[None,:,None]
        cap.append(dx.reshape(-1,N))
    norm=sp.block_diag([np.ones((1,len(g))) for g in edges.values()],format='csr')
    eq=sp.bmat([[None,norm,None,None],[S,-np.vstack(mv),None,None],[H,None,A,-A]],format='csr')
    ub=sp.bmat([[sp.csr_matrix((B.shape[0],nx)),-np.vstack(cap),sp.csr_matrix(B.shape),B]],format='csr')
    gate_rows=np.zeros((m,eq.shape[1]))
    for i in range(m):
        gate_rows[i,nx//2:nx]=1.
        loc=index[i,m]
        gate_rows[i,nx+loc.start:nx+loc.stop]=-np.minimum(20,c)
    ub=sp.vstack([ub,sp.csr_matrix(gate_rows)],format='csr')
    rhs=np.r_[np.ones(len(edges)),np.concatenate([np.tile([1]+[0]*len(p[-1]),5) for p in data]),np.zeros(H.shape[0])]
    if ordered:
        block=np.zeros((eq.shape[0],4*m))
        pos=len(edges)
        for i,p in enumerate(data):
            b=len(p[-1])+1
            for j in range(1,5):
                block[pos+(j+1)*b-1,4*i+j-1]=-1.
                if j<4:block[pos+(j+2)*b-1,4*i+j-1]=1.
            pos+=5*b
        eq=sp.hstack([eq,block],format='csr')
        ub=sp.hstack([ub,sp.csr_matrix((ub.shape[0],4*m))],format='csr')
    cv=np.r_[obj,np.zeros(eq.shape[1]-nx)]
    sol=optimize(cv,eq,ub,rhs,method,tm)
    if sol is None:return None
    if disp:
        for e,loc in index.items():
            xx=sol.x[nx:nx+N][loc]
            print(e,' '.join('%.2f:%.3f'%(c[a] if e[-1]==m else a,b) for a,b in enumerate(xx) if b>.0001))
    if full:return sol,index,eq,ub,rhs
    z=-sol.eqlin.marginals
    i=len(index)
    W=z[i:i+S.shape[0]]
    U=z[i+S.shape[0]:]
    nu=-sol.ineqlin.marginals[-m:]
    return -sol.fun,W,U,nu

@lru_cache(None)
def theta(h,d):
    if h==0:return min(12,-2*ndtri((1-d/100)/2))
    l,u=0.,np.pi
    for k in range(40):
        x=(l+u)*.5
        if joint(h,[1],[1],[x])[0,0,0]>1-d/100:l=x
        else:u=x
    return .5*(l+u)

@lru_cache(None)
def Tq(h,bounds,step):
    low,high=bounds
    x=grid(h,step)
    l=theta(h,low)
    u=theta(h,high)
    x=np.unique(np.r_[x[(x>l)&(x<u)],l,u])
    P=joint(h,np.arange(1,6),np.arange(1,6),x)
    return np.diff(np.round(P,7),axis=1,prepend=0)

def uniq(v):
    a,i=np.unique(v.reshape(len(v),-1),axis=0,return_index=True)
    return v[np.sort(i)]

@lru_cache(None)
def Gq(h,bounds,step,suffix):
    a,b=bounds
    M,c=gates(h,bounds,step)
    if suffix:
        k=min(b,1/h) if h else 0.
        g=min(1.,k*h/(1-5*h))
        suf=g*np.triu(np.ones((5,5)))
        M=np.vstack([M,suf[:,:,None]])
        c=np.r_[c,[k]*5]
    return M,c

def fitm(sz,gate,rr,cb,qs=(.05,),step=.2,suffix=False,**kwargs):
    V={e:uniq(np.concatenate([Tq(q/5,x,step) for q in qs])) for e,x in rr.items()}
    M,c=map(np.concatenate,zip(*(Gq(q/5,cb,step,suffix) for q in qs)))
    Z=uniq(np.round(np.c_[M[:,:,0],np.minimum(20,c)],7))
    return fit(sz,gate,V,Z[:,:5,None],Z[:,-1],**kwargs)

from extract import SCALE,audit,convert
from layout import cases,cuts,qs
from pathlib import Path
import sys,json
def test(params,cert,levels,bounds,step=.035):
    sz,g,edges=params
    m=len(sz)
    constant,coeff,n=audit(sz,g,cert)
    score={}
    nu=cert[-1]
    for q in levels:
        h=q/5
        for e,rr in edges.items():
            V=Tq(h,rr,step).cumsum(1)
            mask=V[:,0,0]<h
            y=V.reshape(-1,25)@np.array(coeff[e]).T
            score[e]=max(score.get(e,-1e30),np.max(np.where(mask,y[:,1],y[:,0])))
        C=np.unique(np.r_[np.arange(0,10.01,.125),np.arange(10.25,20.1,.25),24,32,48,64,90,100,300,2000])
        c=np.unique(np.clip(C,max(bounds[0],1e-9),min(bounds[1],1/h if h else 2000)))
        x=grid(h,step*1.5)
        M=joint(h,np.arange(1,6),c,x)
        for i in range(m):
            e=(i,m)
            p=np.array(coeff[e])
            y=M.transpose(0,2,1)@p.T
            vals=np.where((x[:,None]>np.pi/2) & (h>0),y[:,:,1],y[:,:,0])+nu[i]*np.minimum(20,c)[None,:]
            ne=max(0,p[1][::-1].cumsum().cumsum().max())
            s=min(bounds[1],1/h) if h else 0.
            b=ne*min(1,s*h/(1-5*h))+nu[i]*min(s,20)
            score[e]=max(score.get(e,-1e30),np.max(vals),b)
    return (constant+sum(score.values()))/SCALE

def calc(si,name,sz,g,rr,a):
    h1,h2=[float(x)/5 for x in qs[si:si+2]]
    # c unrestricted above a. For positive rho and ordered prices, the h=0 boundary at t=a suffices.
    M,_=gates(0,(a,a),.08)
    M=np.vstack([M,np.triu(np.ones((5,5)))[:,:,None]])
    c=np.full(len(M),20.)
    for s in [.135,.23,.17,.25]:
        V={e:uniq(np.concatenate([Tq(h,x,s) for h in (h1,h2)])) for e,x in rr.items()}
        result=fit(sz,g,V,M,c,tm=5,ordered=True)
        if result:
            cert=convert(sz,g,result)
            return result[0],cert
def calc0(q,p,a):
    sz,g,rr=p
    M,_=gates(0,(a,a),.092)
    M=np.vstack([M,np.triu(np.ones((5,5)))[:,:,None]])
    c=np.full(len(M),20.)
    for s in [.16,.21,.24]:
        V={e:Tq(q/5,x,s) for e,x in rr.items()}
        result=fit(sz,g,V,M,c,tm=4,ordered=True)
        if result:
            cert=convert(sz,g,result)
            return result[0],cert

def generate(key):
    sl=int(key[0])
    name=key[1]
    k=int(key[2])
    p=cases()[name]
    ranges=cuts(name)
    if k==len(ranges)-2:
        if key in ('0C7','0E7'):res=calc0(.005,p,15.)
        else:res=calc(sl,name,*p,7. if name=='A' else ranges[k]/10)
        return res[1] if res else None
    limits=tuple(map(float,qs[sl:sl+2]))
    a,b=ranges[k:k+2]
    if b==500:b=1000000
    cb=(a/10,b/10)
    special={'0B7':(.0001,.11),'1B7':(.0001,.11),'1B0':(.001,.155)}
    if key in special:
        level,step=special[key]
        trial=[((level,),step)]
    else:trial=[(limits,s) for s in (.155,.21,.125,.24)]
    best=1e10
    solution=None
    for levels,step in trial:
        result=fitm(*p,cb,levels,step=step,suffix=True,tm=6)
        if result is None:continue
        cert=convert(*p[:2],result)
        value=test(p,cert,limits,cb)
        if value<best:best,solution=value,cert
        if value-result[0]<.012 or value<4.965:break
    return solution

if __name__=='__main__':
    out=Path('run/design')
    out.mkdir(parents=True,exist_ok=True)
    keys=[f'{i}{n}{j}' for i in range(5)for n in cases()for j in range(len(cuts(n))-1)]
    for key in (sys.argv[1:] or keys):
        assert key in keys
        cert=generate(key)
        if cert is None:
            print(key,'solver timeout, no certificate')
            continue
        audit(*cases()[key[1]][:2],cert)
        (out/(key+'.json')).write_text(json.dumps(cert,separators=(',',':')),encoding='ascii')
        print(key,'candidate written',flush=True)

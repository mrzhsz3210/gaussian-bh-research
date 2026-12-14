"""Exploration only. Two latent normals, duplicated true nulls and monotone step alternatives."""
from itertools import combinations_with_replacement as choices,product
from pathlib import Path
import numpy as np
from scipy.special import ndtri
from scipy.optimize import minimize_scalar
from scipy.integrate import quad_vec

def prices(l):
    T=np.zeros((7,7,7,7))
    for i,j,a,b in product(range(7),repeat=4):
        t=[i]*l+[j]*(4-l)
        R=max([k for k,p in enumerate(sorted(t+[a,b]),1) if p<k]+[0])
        T[i,j,a,b]=sum(p<R for p in t)/max(1,R)
    assert np.array_equal(T[:,:,0,:],T[:,:,1,:]) and np.array_equal(T[:,:,:,0],T[:,:,:,1])
    return T[:,:,1:,1:]

def joint(q,angles):
    u=q*np.arange(1,7)/6
    z=ndtri(u)
    a=((z[:,None]+z)**2)/4
    b=((z[:,None]-z)**2)/4
    def density(t):
        s=np.pi*t/2
        return .5*np.exp(-a/(2*np.cos(s)**2)-b/(2*np.sin(s)**2))
    C=np.minimum.outer(np.r_[u,1.],np.r_[u,1.])
    last=0.
    for angle in angles:
        if angle>last:
            v,_=quad_vec(density,last,angle,epsabs=1e-16,epsrel=1e-11)
            C[:6,:6]-=v
        last=angle
        yield np.diff(np.diff(np.pad(C,((1,0),(1,0))),axis=0),axis=1)

# Within each true bin, an alternative depending on its latent takes one value.
# Enumerate one monotone function then optimize the other by a finite recurrence.
asc=np.array(list(choices(range(6),7)),dtype=np.int8)
maps=np.concatenate([asc,asc[:,::-1]])
def objective(T):
    M=T[np.arange(7),:,maps,:]
    def cross(P):
        a=np.einsum('sijb,ij->sjb',M,P,optimize=False)
        def dp(q):
            v=q[:,0]
            for i in range(1,7):v=np.maximum.accumulate(v,axis=1)+q[:,i]
            return v.max()
        return max(dp(a),dp(a[:,:,::-1]))
    def same(P):
        a=np.einsum('ijab,ij->iab',T,P,optimize=False)
        def dp(w):
            v=w[0]
            for r in w[1:]:v=np.maximum.accumulate(np.maximum.accumulate(v,axis=0),axis=1)+r
            return v.max()
        return max(dp(a),dp(a[:,::-1]),dp(a[:,::-1,::-1]))
    return cross,same

def scan(qs):
    variants=[(l,*objective(prices(l)))for l in (1,2,3,4)]
    angles=np.linspace(0.,1.,41)
    print('q,split,mode,rho,mixed_excess,null33_excess,ratio',flush=True)
    for q in qs:
        scores=[]
        for t,P in zip(angles,joint(q,angles)):
            for l,c,s in variants:
                scores.append((s(P),l,'same',t))
                if l in (1,2):scores.append((c(P),l,'cross',t))
            scores.append((P[:6,:6].sum()-2*P[:3,:6].sum()+q,0,'null',t))
        def improve(row):
            y,l,label,t=row
            def fn(u):
                P=next(joint(q,[u]))
                if label=='null':return q+P[:6,:6].sum()-2*P[:3,:6].sum()
                return variants[l-1][1 if label=='cross'else 2](P)
            res=minimize_scalar(lambda u:-fn(u),bounds=(max(0,t-.025),min(1,t+.025)),
                                method='bounded',options={'xatol':1e-8})
            return max(row,(-res.fun,l,label,res.x))
        val,l,label,t=improve(max(row for row in scores if row[1]))
        null=improve(max(row for row in scores if not row[1]))[0]
        print(f'{q:g},{l}+{4-l},{label},{np.cos(np.pi*t):.8f},{val-q:.11g},{null-q:.11g},{(val-q)/(null-q):.6g}',flush=True)

if __name__=='__main__':
    scan([.0001,.0005,.001,.002,.005,.01,.02,.03,.04,.05,.06,.08,.1,.125,.15,.2,.25,.3,.4,.5,.6,2/3,.7,.8,.9,.95])


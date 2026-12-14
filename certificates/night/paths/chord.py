"""Singleton correction by conditioning the second lognormal on the first."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'.deps'),str(root/'night/six')]
from tables import D,normal,arb,ctx,upper,require,scale,N,M,cuts,Q,ceil
import numpy as np

steps=4
sig=range(25) # Sigma is in quarters
def correction(k,j):
    if not k:return j*scale//(2*steps)
    s=arb(k)/4
    b=arb(steps+j)/steps
    h=b.log()
    def slope(u):
        a=-u/s-s/2
        return 2*normal(a)-normal(a+h/s)
    l,r=arb(-1000),arb(1000)
    require(slope(l)>0 and slope(r)<0)
    for _ in range(50):
        t=(l+r)/2
        a=slope(t)
        if a>0:l=t
        elif a<0:r=t
        else:raise ArithmeticError
    return upper(D(s,r)-b*D(s,l-h)/2-1+b/2)
def matrices():
    H=np.array([[0]+[correction(k,j) for j in range(1,steps+1)]for k in sig],np.int64)
    require(np.all((H>=0)&(H<=scale//2)))
    diff=np.diff(H,axis=1,prepend=0,append=H[:,-1:])
    # E[phi13 + chord] = sum coefficients times D / scale
    C=-np.diff(diff,axis=1)*np.arange(steps,2*steps+1)
    C[:,0]+=scale
    C=np.c_[C,np.full(len(sig),-scale)]
    require(abs(C).sum(1).max()<=4*scale)
    return H,C

def grid(out,C,first,last,jump,div,pad):
    ranks=[arb(steps+i)/steps for i in range(steps+1)]+[arb(3)]
    us=[arb(j)/(40*div) for j in range(cuts[0]*div,cuts[-1]*div+1)]
    factor=[u.exp()for u in us]
    ns=list(range(first,last+1,jump))
    def kernel(rank):
        logt=rank.log()
        shift=[u-logt for u in us]
        ratio=[x/rank for x in factor]
        def f(s):
            half=s/2
            def d(u,r):
                a=u/s
                v=normal(a-half)+r*normal(-a-half)
                require(v.rad()<arb('1e-10'))
                return int((scale*v).mid().floor().unique_fmpz())
            return [d(u,r)for u,r in zip(shift,ratio)]
        return np.array([f(arb(n)/400)for n in ns],dtype=np.int64)
    mats=np.stack(list(map(kernel,ranks)))
    require(mats.min()>=-1 and mats.max()<=scale+1)
    for k,coeff in enumerate(C):
        val=(coeff@mats.reshape(len(coeff),-1)).reshape(mats.shape[1:])
        val=-((-val)//scale)
        for j,(l,r)in enumerate(zip(cuts,cuts[1:])):
            a=val[:,(l-cuts[0])*div:(r-cuts[0])*div+1].max(1)
            for i,n in enumerate(ns[:-1]):
                require(n//20==(ns[i+1]-1)//20)
                out[k,j,n//20]=max(out[k,j,n//20],int(max(a[i],a[i+1]))+pad)
def build():
    H,C=matrices()
    out=np.zeros((len(sig),M,N),np.int64)
    for l,h,jump,div in [(1,4,1,5),(4,20,2,5),(20,80,5,2),(80,2400,10,1)]:
        r=Q(l,400)
        a=max(1,Q(2,5)/r)
        b=Q(1,4)+Q(3,10)/r
        err=(a*Q(1,40*div)**2+b*Q(jump,400)**2)/8
        if l==1:err=max(err,a*Q(1,40*div)**2/8+Q(2,5)*r)
        pad=4*(ceil(err*scale)+2)
        grid(out,C,l,h,jump,div,pad)
        print('chord',l,h,'pad',pad,flush=True)
    out[:,0,:]=np.maximum(out[:,0,:],upper(arb(-5).exp()))
    for i in range(N-1):
        s=arb(i+1)/20
        val=upper(arb(2)/3*normal((arb(3).log()-8)/s+s/2))
        out[:,-1,i]=np.maximum(out[:,-1,i],val+H[:,-1])
    for j in range(M):
        out[:,j,-1]=upper(D(arb(6),arb(cuts[j+1])/40))if j+1<M else scale
    require(out.min()>0 and out.max()<2*scale)
    return out
if __name__=='__main__':
    build().astype('<i4').tofile('chord.bin')


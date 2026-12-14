"""Verify two-block five-null inequalities over all q, K=6.
Requires python-flint, numpy, Python 3.11 with assertions enabled.
"""
from fractions import Fraction as Q
from math import ceil
from itertools import product
from time import perf_counter
from flint import arb,ctx
import numpy as np

assert __debug__
ctx.prec=112
M=2048
R=1<<25
J=1<<28
PI=arb.pi()
SQRT2=arb(2).sqrt()
ANGLES=np.arange(M,dtype=np.int64)
A=np.arange(1,7)
EXPENSE=[0,0]
ROOTS=[Q(1,50),Q(63,100)]
assert (-arb(2)/SQRT2).erf()/2+arb(1)/2>arb(1)/50

def rational(z):
    return arb(z.numerator)/z.denominator

def normal(x):
    return (-x/SQRT2).erfc()/2

def nearest(y):
    a=round(float(y))
    assert abs(y-a)<1
    return a

def upward(y):
    a=ceil(float(y))+1
    assert y<a
    return a

def prices(a,b):
    """Integer pointwise envelopes, indexed by lambda=j/10."""
    data=np.empty((11,7,7),dtype=np.int64)
    def price(l,i,x):
        return (l*(i==l+1)-(i<=l))*(60//(l+1))*(x<=l+1)
    for i,j in product(range(1,8),repeat=2):
        row=[]
        for x in range(1,8):
            s=sorted([i]*a+[j]*b+[x])
            r=max([0]+[k for k,v in enumerate(s,1) if v<=k])
            v=(a*(i<=r)+b*(j<=r))*(600//(r or 1))
            row.append((v,price(a,i,x)+price(b,j,x)))
        for k in range(11):
            data[k,i-1,j-1]=max(v-k*w for v,w in row)
    assert np.max(abs(data))<2000 and np.all(data[:,6,6]==0)
    base=data[:,:,6].sum(axis=1)+data[:,6,:].sum(axis=1)
    diff=np.diff(np.diff(data,axis=1),axis=2).reshape((11,36))
    assert np.max(abs(diff))<8000
    return base*R, np.minimum(diff,0).T, np.maximum(diff,0).T, np.arange(11)*60

PRICES={(a,b):prices(a,b) for a,b in [(4,1),(3,2)]}

def integration_error(W,D,n):
    # Midpoint error via TV(w) or TV(w'), see clusters.md.
    return (W/n).min(7*D/(4*n*n))

def interp_error(W,D):
    return (W/(2*M)).min(D/(8*M*M))

def midpoint(z,a,b,h,l,tables,i):
    """Normalized C/h at angle nodes, and uniform interpolation error."""
    W=l*(-a-b).exp()/(PI*h)
    assert 0<W<64
    D=arb(0)
    for c in [a,b]:
        if c==0:continue
        assert c>0
        v=c.sqrt()
        D=D.max(2*l*W*(v+1/v))
    n=M
    while not integration_error(W,D,n)<arb(1)/15000:
        n*=2
    assert n<=2**20
    if n not in tables:
        angles=[]
        for t in range(1,2*n,2):
            y=l*t/(2*n)
            if y>PI/2:break
            assert y<PI/2
            s,c=y.sin_cos()
            angles.append((1/(c*c),1/(s*s)))
        tables[n]=angles
    factors=tables[n]
    EXPENSE[1]+=len(factors)
    weights=np.zeros(n,dtype=np.int64)
    factor=J*l/(PI*h)
    for t,(sec,csc) in enumerate(factors):
        weights[t]=nearest(factor*(-a*sec-b*csc).exp())
    assert np.max(abs(weights))<65*J
    acc=np.cumsum(weights,dtype=np.int64)[n//M-1::n//M]
    assert n*65*J<2**61 and J%R==0
    c=np.r_[i*R,i*R-acc//(n*(J//R))]
    err=integration_error(W,D,n)+interp_error(W,D)+arb(1)/J+arb(1)/R
    return c,upward(R*err)

def hr(i,j):
    u=(arb(j)/i).log()
    W=12*arb(i*j).sqrt()/(2*PI).sqrt()
    D=2*W*arb(18).sqrt()
    if i!=j:D=D.max(2*W*arb(288).sqrt()/u)
    c=[i*R]
    for k in range(1,M+1):
        t=arb(6*k)/M
        v=i*normal(u/(2*t)-t)+j*normal(-u/(2*t)-t)
        c.append(nearest(v*R))
    return np.array(c,dtype=np.int64),upward(R*interp_error(W,D))+1

def gates(small,x,h,z):
    # Bound z Delta_l in the small-q range, and Delta_l otherwise.
    H=np.empty((4,M),dtype=np.int64)
    for k in range(1,5):
        if x is None:
            D=(k+1)*(arb(k+1)/k).log()
        else:
            mean=lambda i:(-x[i]**2/2).exp()/(arb(2)*PI).sqrt()/h
            D=((arb(k+1)/k)*mean(k)-mean(k+1))*(z if small else 1)
        assert D>0
        H[k-1,0]=upward(R*arb(k)/(k+1))
        for j in range(1,M):
            if small:
                t=D*M/(12*j)
            elif 2*j>=M:
                H[k-1,j]=0
                continue
            else:
                t=D/(PI*j/M).tan()
            H[k-1,j]=upward(R*arb(k)/(k+1)*(t/(2*SQRT2)).erf())
    np.maximum.accumulate(H[:,::-1],axis=1,out=H[:,::-1])
    assert np.all((H>=0)&(H<=R))
    pair={}
    for a,b in PRICES:
        u,v=H[a-1],H[b-1]
        pair[a,b]=np.r_[u[0]+v[0],[(u[:k+1]+v[k::-1]).max() for k in range(M-1)]]
    return pair

class Endpoint:
    def __init__(self,small,r):
        EXPENSE[0]+=1
        self.r=r
        self.small=small
        t=rational(r)
        if small and r==0:
            h=x=z=None
        else:
            z=1/t.sqrt() if small else None
            h=normal(-z)/6 if small else t/6
            assert 0<h<arb(1)/8
            x=[None]+[-SQRT2*(2*j*h).erfcinv() for j in range(1,7)]
            if small:assert abs(-x[6]-z)<arb("1e-18")
            l=6/z if small else PI/2
        self.gate=gates(small,x,h,z)
        self.C=np.empty((M+1,6,6),dtype=np.int64)
        self.E=np.empty((6,6),dtype=np.int64)
        angles={}
        for i in range(1,7):
            for j in range(i,7):
                if small and r==0:c,e=hr(i,j)
                else:
                    a=arb(0) if not small and (i+j)*r==6 else (x[i]+x[j])**2/8
                    b=arb(0) if i==j else (x[i]-x[j])**2/8
                    c,e=midpoint(z,a,b,h,l,angles,i)
                if small:
                    # C/h <= 12 Phi(-6) beyond t=1.
                    assert 12*normal(arb(-6))*R<1
                    e+=1
                self.C[:,i-1,j-1]=self.C[:,j-1,i-1]=c
                self.E[i-1,j-1]=self.E[j-1,i-1]=e
        self.C=self.C.reshape((M+1,36))
        self.E=self.E.reshape(36)
        assert np.max(abs(self.C))<7*R and np.all((self.E>0)&(self.E<R))

def check(left,right):
    """Return margin against a common all-null witness in units of h/(600R)."""
    assert left.r<right.r and left.small==right.small
    lo,hi=(right,left) if left.small else (left,right)
    lower=lo.C-lo.E
    upper=hi.C+hi.E
    if left.small:lower[-1]=np.minimum(lower[-1],0)
    row=lower[:,-1]-2*upper[:,17]
    reference=max(6*R,6*R+int(row.max()))
    if not left.small and left.r>=Q(1,2):
        reference=max(reference,int((18-6/left.r)*R))
    assert 6*R<=reference<=18*R
    gaps=[]
    for pair,(base,neg,pos,lam) in PRICES.items():
        val=base+lower@neg+upper@pos
        cost=np.maximum(val[:-1],val[1:])+hi.gate[pair][:,None]*lam
        gaps.append(600*reference-int(cost.min(axis=1).max()))
    return gaps

def run(small,ends):
    t=perf_counter()
    n=0;worst=1<<60
    def walk(left,right,depth):
        nonlocal n,worst
        g=check(left,right)
        if min(g)>0:
            n+=1
            worst=min(worst,min(g))
            print('PASS',int(small),left.r,right.r,*g,flush=True)
            return
        assert depth<18,(left.r,right.r,g,left.E.max(),right.E.max())
        middle=Endpoint(small,(left.r+right.r)/2)
        walk(left,middle,depth+1)
        walk(middle,right,depth+1)
    walk(Endpoint(small,ends[0]),Endpoint(small,ends[1]),0)
    print('TOTAL',int(small),n,'min margin',worst,'units h /',600*R,
          'elapsed',round(perf_counter()-t,2),flush=True)

if __name__=='__main__':
    run(True,[Q(0),Q(1,4)])
    run(False,ROOTS)
    print('PASS 4+1 and 3+2 on (0, 63/100], endpoints and midpoints',*EXPENSE)


"""Arb input tables for probabilities on the original, unnormalized scale."""
from array import array
from pathlib import Path
import sys
from flint import arb,ctx
from functools import lru_cache
ctx.prec=96
A,L,P,Q=8192,65536,2**31,2**27
DEN=10**7
rt=arb(2).sqrt()
zero=arb(0)

def near(x):
    j=int((x+arb(1)/2).mid().floor().unique_fmpz())
    assert abs(j-x)<1
    return j

def phi(x):return (1+(x/rt).erf())/2

def common():
    d=array('q',(near((arb(i)/A).sin_pi()*Q) for i in range(A+1)))
    d.extend(near(P*phi(arb(i)/L)) for i in range(8*L+1))
    assert P*(1-phi(arb(8)))<1
    with open('common.bin','wb') as f:d.tofile(f)

@lru_cache(None)
def den(N):return [1/(1-(arb(2*i+1)/(2*N)).cos_pi()) for i in range(N)]
@lru_cache(None)
def ends():return [(arb(i)/A).cos_pi() for i in range(A+1)]

def pair(f,i,j,z,y):
    a=(z+y)**2/4 if i+j!=DEN else zero
    b=(z-y)**2/4 if i!=j else zero
    def slope(t):
        if t==0:return zero
        assert t>0
        return t.sqrt()+1/t.sqrt()
    M=arb.pi()*(-(a+b)/2).exp()*slope(a/2).max(slope(b/2))/4
    N=A
    while 10*M*P>8*N*N*180 and N<8*A:N*=2
    E=int((10*M*P/(8*N*N)).upper().floor().unique_fmpz())+3
    assert 10*M*P/(8*N*N)+2<E<2**20
    c=arb(min(i,j))*P/DEN
    table=array('q',[E,near(c)])
    v=den(N)
    h=P//(2*N)
    for k in range(0,N,N//A):
        u=zero
        for t in range(k,k+N//A):
            u+=(-a*v[N-1-t]-b*v[t]).exp()
        c-=u*h
        table.append(min(table[-1],near(c)))
        assert abs(table[-1]-c)<1
    assert abs(table[-1]-arb(max(0,i+j-DEN))*P/DEN)<E
    table.tofile(f)
    weights=array('i')
    co=ends()
    for k in range(A):
        hi,lo=co[k:k+2]
        l=zero if (k==A-1 and i+j!=DEN) or (k==0 and i!=j) else ((zero if i+j==DEN else -a/(1+lo))+(zero if i==j else -b/(1-hi))).exp()
        u=(-a/(1+hi)-b/(1-lo)).exp()
        weights.extend((max(0,near(32768*l)-1),near(32768*u)+1))
    weights.tofile(f)
    return E

def level(q,knots):
    assert __debug__ and 50000<=q<=620000
    p=[q*i*2 for i in range(1,6)]
    p+=sorted(set(knots)-set(p))
    assert len(p)<=40 and all(15000<=i<=DEN-15000 for i in p)
    z=[(2*arb(t)/DEN-1).erfinv()*rt for t in p]
    assert all(abs(v)<3 for v in z)
    with open('level.bin','wb') as f:
        array('q',[len(p),*p,*(near(arb(t)*P/DEN) for t in p),*(near(v*Q)for v in z)]).tofile(f)
        E=[pair(f,p[i],p[j],z[i],z[j]) for i in range(5) for j in range(i,len(p))]
    print('PASS level',q,'thresholds',len(p),'max error',max(E),'/',P,flush=True)
if __name__=='__main__':
    assert __debug__
    if len(sys.argv)==1:common()
    else:level(int(sys.argv[1]),list(map(int,sys.argv[2:])))

"""Rigorous bivariate proof for 5, 6 and 7 Gaussian tests. Run from this directory."""
import json
from flint import arb,ctx
from fractions import Fraction as F
import numpy as np
from geometry import S,mapping,grid,states

assert __debug__
ctx.prec=96
N,P=20000,10**8
root=arb(2).sqrt()
levels={
 5:[F(j,1000) for j in (614,615,616,617,618,619,620,622,624,625,630,637,647,660,680,700)]+[F(5,7)],
 6:[F(j,1000) for j in (648,650,655)]+[F(2,3)],
 7:[F(698,1000),F(7,10)]
}
def num(q):
    return arb(q.numerator)/q.denominator

def basis(cuts):
    z=[(num(v)*2-1).erfinv()*root for v in cuts[1:-1]]
    d=len(z)
    m,l=mapping(d)
    integral=np.zeros((l,N+1),dtype=np.int64)
    for i in range(d):
        for j in range(i,d-i):
            a,b=z[i]+z[j],z[i]-z[j]
            a,b=-(a*a)/4,-(b*b)/4
            term=arb(0)
            row=integral[m[i,j]]
            for k in range(N):
                term+=(a*den[N-1-k]+b*den[k]).exp()
                x=term*(P//N)
                r=int((x+arb(1)/2).mid().floor().unique_fmpz())
                assert abs(x-r)<1 and 0<=r<=P
                row[k+1]=r
    return integral

def bound(W,cuts,arr,lo,hi):
    d=len(W)-1
    offset=sum((b-a)*int(W[k,k]) for k,(a,b) in enumerate(zip(cuts,cuts[1:])))
    D=W[:-1,:-1]+W[1:,1:]-W[1:,:-1]-W[:-1,1:]
    m,l=mapping(d)
    coeff=np.array([D[m==j].sum() for j in range(l)])
    V=sum(abs(int(c)) for c in coeff)
    assert P*V<2**63
    mass=int((coeff@arr[:,lo:hi+1]).min())
    return (offset-F(mass,2*P)+V*(F(1,2*N)+F(1,2*P)))/S

def verify(K,left,right,tables):
    cuts,bins=grid(K,right)
    assert all(b>a for a,b in zip(cuts,cuts[1:]))
    assert cuts==[1-v for v in cuts[::-1]]
    mat,size=mapping(len(bins))
    arr=basis(cuts)
    threshold=N//(10 if K==7 else 8)
    target=min(3*left-1,left*(K+K//2)/K)
    worst=F(0)
    checks=0
    for n in range(3,K):
        for mode in (['all'] if n<K-1 else ['far','close']):
            score,tags,fac,mult,parts=states(K,n,bins,mode=='close')
            w=np.array(tables[f'{n}_{mode}'],dtype=np.int64)
            assert w.shape==(parts,size) and np.all((-3*S<=w)&(w<=3*S))
            assert 840*int(fac.sum())*3*S<2**63
            assert np.all(840*(fac@w.ravel()[tags])>=score*S*mult)
            checks+=len(score)
            val=F(0)
            for j,W in enumerate(w[:,mat]):
                lo=threshold if mode=='far' else 0
                hi=threshold if mode=='close' and j==0 else N
                val+=bound(W,cuts,arr,lo,hi)
            worst=max(worst,val)
            assert val<target,(K,n,mode,right,val,target)
    rounded=-((-worst*10**8)//1)
    assert F(rounded,10**8)<target
    print('OK',K,left,right,checks,F(rounded,10**8),'<',target,flush=True)
    return checks

if __name__=='__main__':
    assert P%N==0 and N%40==0
    den=[1/(1-(arb(2*j+1)/(2*N)).cos_pi()) for j in range(N)]
    with open('weights.json') as f:
        data=json.load(f)
    total=0
    for K,cuts in levels.items():
        assert cuts[-1]==F(K,K+K//2)
        for a,b in zip(cuts,cuts[1:]):
            assert F(1,2)<a<b<1
            total+=verify(K,a,b,data[f'{K}_{b}'])
    print('PASS',total,'bin configurations with multiplicities')


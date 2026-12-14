"""Exact discrete envelope, angular residual and assembly for two repeated pairs."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from flint import arb,ctx
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from wide.check import example

assert __debug__
ctx.prec=90
M,P=1<<18,1<<29
J=M*P
err=120*((P+6)//7+M)
def discrete():
    states=range(1,8)
    def baseline(i):return 30 if i<=2 else 15 if i<=4 else 0
    def cost(i):return -5 if i<=2 else 5 if i==3 else 0
    a=np.zeros((7,7),dtype=np.int64)
    d=np.full((7,7),-300,dtype=np.int64)
    for i,j,x,y in product(states,repeat=4):
        k=max([0]+[r for r,v in enumerate(sorted([i,i,j,j,x,y]),1) if v<=r])
        f=60*((i<=k)+(j<=k))//max(1,k)
        s=f-baseline(i)-baseline(j)-((x<=3)+(y<=3))*(cost(i)+cost(j))
        a[i-1,j-1]=max(a[i-1,j-1],f)
        d[i-1,j-1]=max(d[i-1,j-1],s)
    assert d.min()>=-30 and d[6].max()==d[6].min()==0
    print('PASS states',7**4,'unrestricted scores then residuals')
    print(a)
    print(d)
    return a,d
def tables():
    z=[(arb(k)/60-1).erfinv()*arb(2).sqrt() for k in range(1,7)]
    assert all((-x*x/2).exp()/2<arb(1)/7 for x in z)
    co=[(arb(2*i+1)/(2*M)).cos_pi() for i in range(M)]
    inv=[(1/(1+c),1/(1-c)) for c in co]
    def calc(x,y):
        a,b=-(x+y)*(x+y)/4,-(x-y)*(x-y)/4
        def term(s,t):
            v=(a*s+b*t).exp()*(P//2)
            i=round(float(v))
            assert abs(v-i)<1
            return i
        return np.r_[0,np.fromiter((term(s,t) for s,t in inv),dtype=np.int64,count=M).cumsum()]
    return {(i,j):(i+1)*J-120*calc(z[i],z[j]) for i in range(6) for j in range(i,6)}
def integrate(a,tab):
    assert a[6,6]==0 and np.array_equal(a,a.T)
    v=np.full(M,2*J*sum((i+1)*int(a[i,6]-a[i+1,6]) for i in range(6)),dtype=np.int64)
    coeff=np.diff(np.diff(a,axis=0),axis=1)
    assert abs(int(v[0]))<500*J and abs(coeff).sum()<500
    for (i,j),z in tab.items():
        k=int(coeff[i,j])*(1 if i==j else 2)
        v+=k*(z[:-1]+err if k>0 else z[1:]-err)
    return v
def main():
    a,d=discrete()
    tab=tables()
    u=integrate(a,tab)-180*J
    w=integrate(d,tab)
    print('PASS residual and envelope tables',len(tab),M,'error',err,flush=True)
    text=Path('gates.txt').read_text(encoding='utf-8-sig').strip().splitlines()
    assert text[-42].startswith('PASS intervals')
    gates=dict(tuple(map(int,s.split())) for s in text[-41:])
    assert sorted(gates)==list(range(4,45))
    best=Q(-10**8)
    for b in range(0,45):
        st=b*M//64
        end=(b+1)*M//64 if b<44 else M
        cand=u[st:end]
        if b>=4:
            addon=Q(gates[b]*10*J,10**6)
            cand=np.minimum(cand,w[st:end]+int(-(-addon//1)))
        bound=Q(4*int(cand.max()),J)
        print(b,'upper in h^2 millionths',-(-bound*10**6//1))
        best=max(best,bound)
    print('worst excess in h^2',best,float(best))
    center=Q(1,20)+best/14400
    ctx.prec=112
    z=(1-arb(50001)/500000).erfinv()*arb(2).sqrt()
    assert (-z*z/2).exp()<arb(27)/100
    assert center<Q(500881,10000000)
    assert example(Q(49999,1000000))>arb(5011834)/100000000
    print('PASS separated copies, total normalized angle <= 1/100000')
    for l,r,k in [(Q(49999,1000000),Q(1,20),Q(11,5)),(Q(1,20),Q(50001,1000000),Q(8))]:
        v=example(l)
        f=center+(r-l)*k
        print('levels',l,r,'mixed at most',f,'all-null example',v.str(20))
        assert arb(f.numerator)/f.denominator<v
    print('PASS')
if __name__=='__main__':main()


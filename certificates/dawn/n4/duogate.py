"""Sharper rank-three gate bounds for the two-pair argument."""
from fractions import Fraction as F
from flint import arb,ctx
import numpy as np

assert __debug__
ctx.prec=80
M,P,L=2**16,2**27,2**22
J=M*P
eps=F(1,1250)
bands=range(16,45)
assert J%L==0 and M%64==0 and 400*J<2**62
assert 120*((F(2,18)+F(1,13))/M+F(3,P))+F(45,100000)<eps

def z(v):
    return (2*v-1).erfinv()*arb(2).sqrt()

x1,x2=z(arb(2)/120),z(arb(3)/120)
for x,k in ((x1,18),(x2,13)):
    assert (-x*x/2).exp()/2<arb(1)/k
    assert ((arb(-1)/2).exp()+abs(x))/(2*arb.pi()).sqrt()<arb(11)/10

def nodes():
    def visit(l,r,y,Y):
        def ok(z0,c):
            if c*(r-l)*100000<=45*L:return True
            if l==0 or r==L:return False
            d=(y-z0).max(z0-Y)
            return d>0 and 11*c*(r-l)*100000*(Y-y)<450*L*d
        if ok(x1,60) and ok(-x2,30):
            yield r,Y
            return
        k=(l+r)//2
        assert l<k<r
        t=z(arb(k)/L)
        yield from visit(l,k,y,t)
        yield from visit(k,r,t,Y)
    yield from visit(0,L,None,None)

def record():
    co=[(arb(2*i+1)/(2*M)).cos_pi()for i in range(M)]
    inv=[(1/(1+c),1/(1-c))for c in co]
    def integral(x,y):
        a,b=-(x+y)*(x+y)/4,-(x-y)*(x-y)/4
        def rounded(s,t):
            v=(a*s+b*t).exp()*(P//2)
            i=round(float(v))
            assert 0<=i<=P//2 and abs(v-i)<1
            return i
        return np.r_[0,np.fromiter((rounded(s,t)for s,t in inv),dtype=np.int64,count=M).cumsum()]
    peak={b:0 for b in bands}
    seq=list(nodes())
    print('intervals',len(seq),flush=True)
    for i,(k,y) in enumerate(seq,1):
        if k==L:break
        start=2*min(2*J,120*k*(J//L))-min(3*J,120*k*(J//L))-J
        d=start-120*(2*integral(x1,y)-integral(x2,y))
        s=np.maximum.accumulate(d[::-1])[::-1]
        for b in bands:
            c=b*(M//64)
            peak[b]=max(peak[b],int((s[:c+1]+s[c::-1]).max()))
        if i%50==0:print('progress',i,k,flush=True)
    print('PASS intervals',len(seq),'M',M,'P',P,flush=True)
    for b in bands:print(b,-(-(F(peak[b],J)+2*eps)*10**6//1))

if __name__=='__main__':record()

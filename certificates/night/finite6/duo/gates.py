"""Two equal pairs. Upper bounds for one alternative passing rank three."""
from fractions import Fraction as Q
from flint import arb,ctx
import numpy as np

assert __debug__
ctx.prec=72
N,M,P,L=4096,8192,1<<24,1<<20
J=M*P
bands=range(4,45)
eps=Q(8,1000)
assert 120*((Q(2,18)+Q(1,13))/M+Q(3,2*P)+Q(1,18*N))+Q(3,1000)<eps
def z(q):return (2*q-1).erfinv()*arb(2).sqrt()
xs=[z(arb(k)/120) for k in (2,3)]
for x,k in zip(xs,(18,13)):
    assert (-x*x/2).exp()/2<arb(1)/k
cos=[(arb(2*i+1)/(2*M)).cos_pi() for i in range(M//2)]
inv=[(1/(1+c),1/(1-c)) for c in reversed(cos)]

def integral(x,y):
    a,b=-(x+y)*(x+y)/4,-(x-y)*(x-y)/4
    def term(s,t):
        v=(a*s+b*t).exp()*(P//2)
        i=round(float(v))
        assert abs(v-i)<1
        return i
    vals=np.fromiter((term(s,t) for s,t in inv),dtype=np.int64,count=M//2)
    return np.r_[0,np.cumsum(vals)[M//N-1::M//N]][::-1]

def profile(k):
    assert J%L==0
    if k==L:return np.zeros(N//2+1,dtype=np.int64)
    y=z(arb(k)/L)
    return 120*(2*integral(xs[0],y)-integral(xs[1],y))+(k-L)*(J//L)

def main():
    best={b:Q(0) for b in bands}
    count=0
    l=L//120
    while l<L:
        k=min(L,l+l//1000)
        d=profile(k)
        v=Q(k,L)
        one=min(Q(1),Q(int(d.max()),J)+eps)
        negative=one-(1-v)
        suf=np.maximum.accumulate(d[::-1])[::-1]
        for b in bands:
            c=b*N//64-1
            lo=max(0,c-N//2)
            hi=min(c,N//2)
            value=int((d[lo:hi+1]+suf[c-hi:c-lo+1][::-1]).max())
            if c<N//2:value=max(value,int(suf[c+1])+int(suf[0]))
            best[b]=max(best[b],negative,min(2,Q(value,J)+2*eps))
        count+=1
        l=k
        if count%200==0:print('progress',count,k,flush=True)
    print('PASS intervals',count,'M',M,'N',N)
    for b in bands:print(b,-(-best[b]*10**6//1))

if __name__=='__main__':main()


"""Prepare one threshold at a time. Binary tables are temporary check inputs."""
import tables
from tables import A,N,P,Q,rt,arb,zero,near,init
from array import array
from pathlib import Path
import sys
E2=65536
r=arb(1)/120
z=[(2*i*r-1).erfinv()*rt for i in range(1,7)]
co=[(arb(k)/A).cos_pi() for k in range(A+1)]

def quantile(k):
    if k%1000==0 and 1000<=k<=6000:return z[k//1000-1]
    if k>60000:return -quantile(120000-k)
    return (2*arb(k)/120000-1).erfinv()*rt

def threshold(k):
    if k==0 or k==120000:return 0
    z0=quantile(k)
    assert abs(z0)<4
    return near(Q*z0)

def tablefile(k):
    assert 0<k<120000
    z0=quantile(k)
    d=[threshold(k)]
    for i,x in enumerate(z):
        same=(i+1)*1000==k
        opp=(i+1)*1000+k==120000
        y=x if same else z0
        # Switch signs exactly when a quantile is complementary.
        if opp:
            assert tables.error(x,x,r)*P+2<E2
        else:
            assert tables.error(x,y,r)*P+2<E2,(k,i)
        c=min(arb(i+1),arb(k)/1000)*P
        d.append(near(c))
        a=(x+y)*(x+y)/4 if not opp else zero
        b=(x-y)*(x-y)/4 if not same else zero
        for j in range(A):
            s=zero
            for t in range(j*(N//A),(j+1)*(N//A)):
                s+=(-a*tables.den[N-1-t]-b*tables.den[t]).exp()
            c-=s*(60*P/N)
            d.append(min(d[-1],near(c)))
            assert abs(d[-1]-c)<1
    for i,x in enumerate(z):
        a=(x+z0)*(x+z0)/4 if (i+1)*1000+k!=120000 else zero
        b=(x-z0)*(x-z0)/4 if (i+1)*1000!=k else zero
        for t in range(A):
            hi,lo=co[t],co[t+1]
            m=zero if t==A-1 or t==0 else 60*(-a/(1+lo)-b/(1-hi)).exp()
            M=60*(-a/(1+hi)-b/(1-lo)).exp()
            d.extend((max(0,near(65536*m)-1),near(65536*M)+1))
    assert len(d)==1+6*(3*A+1)
    return array("q",d)

if __name__=='__main__':
    init()
    for arg in sys.argv[1:]:
        k=int(arg)
        with Path(f'g{k}.bin').open('wb') as h:tablefile(k).tofile(h)
        print('prepared',k,flush=True)


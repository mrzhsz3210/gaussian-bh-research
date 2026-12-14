"""Arb midpoint tables for projected probabilities, with unit scale h=1."""
from array import array
from pathlib import Path
import sys
from multi import edges
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import tables as t
from tables import arb,near,rt,P,Q,N,zero
A=4096
E=1024
t.A=A

def ball(x):
    return arb(x.numerator)/x.denominator

def make(path,q,K=6,A=A):
    D=2*K
    H=D*(D+1)//2
    t.A=A
    t.init()
    cuts=edges(K,q)[1:-1]
    z=[(2*ball(c)-1).erfinv()*rt for c in cuts]
    assert all(abs(x)<arb('1.6') for x in z)
    values=array('q',t.common())
    values.extend(near(x*Q) for x in z)
    values.extend(near(ball(p)*P) for p in cuts)
    co=[(arb(i)/A).cos_pi() for i in range(A+1)]
    C=array('q')
    w=array('q')
    cache={}
    for i,x in enumerate(z):
        for j in range(i,D):
            pair=(cuts[i],cuts[j])
            if pair in cache:
                prev,weights=cache[pair]
                C.extend(prev)
                w.extend(weights)
                continue
            same=cuts[i]==cuts[j]
            opp=cuts[i]+cuts[j]==1
            y=z[j]
            assert t.error(x,x if same or opp else y,arb(1))*P+2<E,(q,i,j)
            a=zero if opp else (x+y)**2/4
            b=zero if same else (x-y)**2/4
            assert a>0 or b>0 or cuts[i]==cuts[j]==1/2
            c=ball(cuts[i])*P
            vals=array('q',[near(c)])
            wt=array('q')
            for k in range(A):
                s=zero
                for u in range(k*(N//A),(k+1)*(N//A)):
                    s+=(-a*t.den[N-1-u]-b*t.den[u]).exp()
                c-=s*(P//(2*N))
                vals.append(min(vals[-1],near(c)))
                assert abs(vals[-1]-c)<1
                hi,lo=co[k:k+2]
                m=zero if k==0 or k==A-1 else (-a/(1+lo)-b/(1-hi)).exp()/2
                M=(-a/(1+hi)-b/(1-lo)).exp()/2
                wt.extend([max(0,near(65536*m)-1),near(65536*M)+1])
            cache[pair]=vals,wt
            C.extend(vals)
            w.extend(wt)
    assert len(C)==H*(A+1) and len(w)==2*H*A
    with Path(path).open('wb') as f:
        for bank in (values,C,w):bank.tofile(f)



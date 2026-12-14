"""Arb-enclosed constants for the angular integral, including the h=0 limit."""
from flint import arb,ctx
from array import array
from pathlib import Path
from layout import qs
import sys,time
ctx.prec=128
SQ2=arb(2).sqrt()
C=(2*arb.pi()).sqrt()
def quant(h):
    return (2*h).erfcinv()*SQ2

def binary(x):
    if x==0:return 0.
    v=float(x)
    assert 1e-30<abs(v)<1e6
    assert abs(arb(v)-x)<abs(x)/2**46
    return v
def levels(n):
    last=None
    for j in range(len(qs)-1):
        a,b=(arb(t)/5 for t in qs[j:j+2])
        start=1/quant(a)**2 if j else arb(0)
        stop=1/quant(b)**2
        for k in range(n):
            if k==0:h=a
            else:
                z=(n/((n-k)*start+k*stop)).sqrt()
                h=(z/SQ2).erfc()/2
            if last is not None:assert last<h
            last=h
            yield h
    assert last<b
    yield b

def knots(f):
    # t in units of 1/(100 f)
    return (list(range(5,1000*f+1,5))+list(range(1000*f+10,2000*f+1,10))+
            list(range(2000*f+50,4000*f+1,50))+list(range(4000*f+200,9400*f+1,200)))
def points(h,ts):
    if h==0:
        def stats(t):return t.log(),arb(1),t
        m=0
    else:
        z=quant(h)
        m=C*h*(z*z/2).exp()
        def stats(t):
            x=z if t==1 else quant(t*h)
            return (z-x)/m,m*x,((z*z-x*x)/2).exp()
    grid=[stats(arb(j)) for j in range(1,6)]
    yield binary(h) if h>arb('1e-20') else 0.
    yield binary(m*m/4) if m else 0.
    yield binary(2/m) if m else 0.
    for t in ts:
        y,w,b=stats(t)
        for i,(x,v,a) in enumerate(grid,1):
            n=(a*b).sqrt()/C
            A=(v+w)**2/32
            B=(x-y)**2/2 if t!=i else arb(0)
            assert 0<n<10 and 0<=A<1 and 0<=B<200,(h,i,t,n,A,B)
            yield binary(n)
            yield binary(A)
            yield binary(B)
def build(n,f,path):
    timer=time.time()
    kk=knots(f)
    ts=[arb(i)/(100*f) for i in kk]
    with open(path,'wb') as out:
        array('i',[n,f,len(ts),*kk]).tofile(out)
        array('d',[binary((-arb(i)/32).exp()) for i in range(1281)]).tofile(out)
        for i,h in enumerate(levels(n)):
            a=array('d',points(h,ts))
            assert len(a)==3+15*len(ts)
            a.tofile(out)
            if i%n==0:print(i,round(time.time()-timer,3),flush=True)
if __name__=='__main__':
    build(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])




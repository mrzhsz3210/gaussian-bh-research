"""Upper certificate for the independent-residual critical two-sided limit.
Region D>=7/2 and a separate small-variance bound D<=8/25.
"""
from functools import cache
from math import comb
from flint import ctx,arb
assert __debug__
ctx.prec=112
rt=arb(2).sqrt()
density=1/(2*arb.pi()).sqrt()
scale=10**6

def cdf(x):
    return (-x/rt).erfc()/2

@cache
def beta(k):
    return (1+arb(1)/k).log()

def peak(D,k):
    # Return enclosure of the unique turning point and of the peak.
    a=beta(k)/D
    def score(x):
        return (k+1)*cdf(-x-a)-k*cdf(-x)
    l,r=arb(-30),arb(10)
    assert score(l)>0 and score(r)<0
    for _ in range(40):
        m=(l+r)/2
        v=score(m)
        if v>0:l=m
        else:
            assert v<0
            r=m
    root=l.union(r)
    return root,cdf(root+a-D)-cdf(root-D)

def tiny():
    # n<=10 up to D=.32, n<=42 up to D=.25. Jensen with p=sqrt(2 log n)/D.
    def M(n,d):return ((2*arb(n).log()).sqrt()*d-d*d/2).exp()
    small=arb(1)/4
    large=arb(8)/25
    assert M(10,large)<2 and M(42,small)<2
    lo=small/rt
    hi=large/rt
    pair=2*(2*cdf(lo)-1-cdf(hi-beta(1)/(rt*large))+2*cdf(-hi-beta(1)/(rt*small)))
    assert pair>0
    bound=M(42,large)/2-5*pair/4
    assert bound<1
    print('PASS D <= 8/25','pair',pair.str(12),'gap cap',bound.str(12),flush=True)

@cache
def distribution(n,J,g,one=False):
    # First J descending standard normal order statistics of n-1 variables.
    points=[arb(k)/g for k in range(-2*g,6*g+1)]
    probs=[]
    for x in points:
        a=cdf(x)
        b=1-a
        s=arb(0)
        row=[]
        for j in range(J):
            s+=comb(n-1,j)*a**(n-1-j)*b**j
            row.append(s)
        probs.append(row)
    weights=[]
    for i in range(len(points)-1):
        q=[b-a for a,b in zip(probs[i],probs[i+1])]
        weights.append([2*u if one else u+v for u,v in zip(q+[arb(0)],[arb(0)]+q)])
    return points[:-1],weights

def floorLoss(D,n,J,g,one=False):
    # Loss at D and uniform linear bound on its possible decrease to the right.
    points,pmf=distribution(n,J,g,one)
    b=[beta(k)/D for k in range(1,J+2)]
    loss=slope=arb(0)
    for i,z in enumerate(points):
        t=z-D
        c=cdf(t)
        p=cdf(-z)
        v=(D*(z-D/2)).exp()
        row=arb(0)
        for k,(w,a) in enumerate(zip(pmf[i],b),1):
            F=cdf(t+a)-c+v*((k+1)*cdf(-z-a)/k-p)
            row+=F*w
        loss+=row
        slope+=row*(D+arb(1)/10-z).max(arb(0))
    return loss/2,slope/2

def upper(D,m,one=False):
    peak1=peak(D,1)[1]
    v=peak(D,2)[0]
    p=cdf((arb(m+1)/3).log()/D-v)
    return (peak1 if one else peak1/2)+(m-1)*p*density*beta(2)/D

def verify(n,m,first,last,J,g,one=False):
    a=first
    count=0
    while a<last:
        D=arb(a)/scale
        pos=upper(D,m,one)
        loss,slope=floorLoss(D,n,J,g,one)
        left=m*(pos-loss)
        assert left<1 and slope>0,(a,n,m,left,slope)
        # Pick a step with spare margin. The check below uses only Arb.
        step=max(1,min(100000,last-a,int(.96*float((1-left)/(m*slope))*scale)))
        b=a+step
        claim=left+m*slope*step/scale
        assert a<b<=last and step<=100000 and claim<1
        print('row',n,m,a,b,J,g,'upper',claim.str(12),flush=True)
        a=b
        count+=1
    print('PASS band',n,m,first,last,J,g,'rows',count,flush=True)

if __name__=='__main__':
    tiny()
    tail=42*upper(arb(6),42)
    assert tail<1
    print('PASS D >= 6',tail.str(12),flush=True)
    for n,m in [(2,16),(17,27),(28,34),(35,38),(39,40),(41,41)]:
        verify(n,m,3500000,6000000,min(6,n-1),64)
    for a,b,J,g in [(350,485,6,64),(485,514,8,160),(514,525,10,500),
                    (525,539,12,1000),(539,551,10,500),(551,600,8,160)]:
        verify(42,42,a*10000,b*10000,J,g)
    print('PASS large and tiny')

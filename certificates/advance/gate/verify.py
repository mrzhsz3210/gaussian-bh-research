"""Certify every bivariate price in ../one/gates.txt with python-flint."""
from functools import lru_cache
from pathlib import Path
from flint import arb,ctx

ctx.prec=96
T=2**24
C=T*10**6
SQ=arb(2).sqrt()
PI=arb.pi()
N=16
RULE=[arb.legendre_p_root(N,k,weight=True) for k in range(N)]

@lru_cache(None)
def quantile(c):
    return -SQ*(2*arb(c)/C).erfcinv()

X=[quantile(i*(C//100)) for i in range(1,6)]
BASE=[(-x*x/2).exp() for x in X]

@lru_cache(None)
def trig(t):
    return (arb(t)/T).sin_cos_pi()

@lru_cache(None)
def nodes(t):
    # Integrate between 1/2 and t in dyadic panels, reflected if needed.
    result=[]
    a=T//2
    end=min(t,T-t)
    while a>end:
        b=max(end,a//2)
        m,h=arb(a+b)/(2*T),arb(a-b)/(2*T)
        for x,w in RULE:
            s,r=(m+x*h).sin_cos_pi()
            result.append(((r if t<T//2 else -r),-1/(2*s*s),h*w))
        a=b
    return result

@lru_cache(None)
def cdfs(c,t):
    p=arb(c)/C
    if c==0 or c==C:return tuple(p*j/100 for j in range(1,6))
    if t==0:return tuple(arb(min(c,j*(C//100)))/C for j in range(1,6))
    if t==T:return tuple(arb(max(0,c+j*(C//100)-C))/C for j in range(1,6))
    y=quantile(c)
    out=[]
    for j,(x,base) in enumerate(zip(X,BASE),1):
        area=arb(0)
        for r,v,w in nodes(t):
            z=y-r*x
            area+=w*(v*z*z).exp()
        value=p*j/100+base*area*(1 if 2*t<T else -1)/2
        out.append(value+arb(0,arb(2)**(-2*N)))
    return tuple(out)

def derivatives(l,h,a,b,S,diff,M):
    # Box bounds, including limits at singular correlations.
    sa,ra=trig(a)
    sb,rb=trig(b)
    r=ra.union(rb)
    s=sa.union(sb)
    if 2*a<=T<=2*b:s=s.union(arb(1))
    dt=M*PI*s
    if l==0 or h==C:
        for d,base in zip(diff,BASE):dt-=50*d*arb(0).union(base)
        return 100*arb(min(S)).union(arb(max(S))),dt
    y=quantile(l).union(quantile(h))
    dc=arb(S[-1])
    for d,x,base in zip(diff,X,BASE):
        if not d:continue
        v=x-r*y
        z=y-r*x
        if s>0:
            cond=(-v/(s*SQ)).erfc()/2
            low=z.abs_lower()/s.upper()
            high=z.abs_upper()/s.lower()
            density=(-low*low/2).exp().union((-high*high/2).exp())
        else:
            cond=arb(0).union(arb(1))
            low=z.abs_lower()/s.upper()
            density=arb(0).union((-low*low/2).exp())
        dc+=d*cond
        dt-=50*d*base*density
    return dc*100,dt

def anchor(l,h,scale,d):
    if d>0:return h,arb(0)
    if d<0:return l,arb(0)
    m=(l+h)//2
    return m,d.abs_upper()*(h-m)/scale

def certify(row):
    left,right,*S,M,R,V=row
    if len(S)!=6 or not (0<=left<right<=10**6):raise ValueError(row)
    diff=[u-v for u,v in zip(S,S[1:])]
    boxes=[(left*T,right*T,i*(T//8),(i+1)*(T//8),R if i==0 else 0) for i in range(8)]
    count=0
    worst=None
    while boxes:
        count+=1
        l,h,a,b,fee=boxes.pop()
        dc,dt=derivatives(l,h,a,b,S,diff,M)
        c,ec=anchor(l,h,C,dc)
        t,et=anchor(a,b,T,dt)
        f=100*(S[-1]*arb(c)/C+sum(d*p for d,p in zip(diff,cdfs(c,t))))-M*trig(t)[1]-fee
        val=f+ec+et
        if val<V:
            bound=int((val*1000).upper().ceil().unique_fmpz())
            worst=bound if worst is None else max(worst,bound)
            continue
        if f>V or (h-l<=1 and b-a<=1):
            raise ArithmeticError(('not certified',row,c,C,t,T,f,val))
        if h-l>1 and (b-a<=1 or ec>et):
            k=(l+h)//2
            boxes.extend([(l,k,a,b,fee),(k,h,a,b,fee)])
        else:
            k=(a+b)//2
            boxes.extend([(l,h,a,k,fee),(l,h,k,b,fee)])
    return count,worst

def main():
    lines=Path(__file__).resolve().parents[1].joinpath('one/gates.txt').read_text(encoding='utf-8-sig').splitlines()
    if len(lines)!=int(lines[0])+1 or len(lines)<2:raise ValueError('row count')
    for i,line in enumerate(lines[1:],1):
        row=list(map(int,line.split()))
        count,ub=certify(row)
        print('row',i,'boxes',count,'upper x1000',ub,'target x1000',1000*row[-1],flush=True)
    print('PASS',len(lines)-1,'rows')
if __name__=='__main__':main()


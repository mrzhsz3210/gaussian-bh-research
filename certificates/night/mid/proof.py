"""Integer check of BH states and affine threshold interpolation via interval arithmetic."""
from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache
from flint import arb,acb,ctx
import tables
ctx.prec=112
assert __debug__
DEN=10**7
P=2**31
UNIT=10**6
pairs=list(combinations_with_replacement(range(6),2))
lookup={u:j for j,u in enumerate(pairs)}
def require(v,item):
    if not v:raise ArithmeticError(item)
def shape(coeff,d):
    require(len(coeff)==21*d and all(type(c)==int and abs(c)<=300000 for c in coeff),'price')
    return {(x,y,z):coeff[d*lookup[tuple(sorted((x,z)))]+y] for x,y,z in product(range(6),range(d),range(6))}
def domain(kind,cut):
    a,b=(0,cut,0,0),(cut,32,0,0)
    if kind=='U':return [(cut,32,cut,cut),b]
    if kind=='M':return [a,a]
    if kind=='P':return [a,b,a,b]
    raise ValueError(kind)
def interval(row,k):
    (rank,a,b),=row['edges']
    require(rank==(3 if row['mode']=='M' else 2) and 0<=a<b<len(k),'gate')
    return ([0,a] if a else [0])+[b]+([len(k)-1] if b<len(k)-1 else [])
def chains(data):
    q,k=data['q'],data['knots']
    require(len(q)==len(k) and len(q)==2 and 50000<=q[0]<=q[-1]<=620000,'levels')
    for u in k:
        require(u==sorted(set(u)) and len(u)==len(k[0]) and u[0]==0 and u[-1]==DEN,'partition')
    require(0<data['cut']<16 and 1<=data['S']<=100000,'geometry')
    for kind in 'UMP':
        start=0
        for row in data['rows']:
            if row['mode']!=kind:continue
            (rank,a,b),=row['edges']
            require(start==a and a<b,'gap')
            start=b
        require(start==len(k[0])-1,'last')
@lru_cache(None)
def loss(t,s):
    n=max(i for i in range(6) if sum(x<i for x in t)+(s<i)>=i)
    return (60//max(1,n))*sum(x<n for x in t)
def discrete(data,row):
    kind,S=row['mode'],data['S']
    k=data['knots'][0]
    knots=interval(row,k)
    (rank,l,r),=row['edges']
    d=len(knots)-1
    costs=row['coeff']
    require(len(costs)==len(domain(kind,data['cut'])),'length')
    C=[shape(c,6 if i<len(costs)//2 else d) for i,c in enumerate(costs)]
    if kind=='U':
        require(all(v==C[0][j,k,i] for (i,j,k),v in C[0].items()),'sym')
    count=0
    for a,b in product(pairs,repeat=2):
        t=a+b
        for s,(x,y) in enumerate(zip(knots,knots[1:])):
            if kind=='U':
                v=15*sum(C[0][idx] for idx in combinations(t,3))+10*sum(C[1][i,s,j]for i,j in combinations(t,2))
            elif kind=='M':
                i,j=a;u,w=b
                v=15*(sum(C[0][i,p,j]for p in b)+sum(C[0][u,p,w]for p in a))
                v+=30*(C[1][i,s,j]+C[1][u,s,w])
            else:
                i,j=a;u,w=b
                v=30*(sum(C[0][i,p,j]for p in b)+sum(C[1][u,p,w]for p in a))
                v+=60*(C[2][i,s,j]+C[3][u,s,w])
            for alt in range(6):
                if (y<=l and alt<rank) or (x>=r and alt>=rank):continue
                count+=1
                require(v>=S*loss(t,alt),(kind,t,s,alt,v,S*loss(t,alt)))
    return count
def z(p):return arb(2).sqrt()*(2*p-1).erfinv()
@lru_cache(None)
def two(q,rho):
    p=arb(q)/UNIT
    r=arb(rho)/10000
    if rho==-10000:
        return p+(2*p-1).max(0)-(7*p/5-1).max(0)-(8*p/5-1).max(0)
    require(-10000<rho<=0,'rho')
    def c(a,b):
        x,y=z(a),z(b)
        def f(t,analytic):
            h=1-t*t
            return (-(x*x+y*y-2*x*y*t)/(2*h)).exp()/h.sqrt(analytic=analytic)
        return a*b+acb.integral(f,0,r).real/(2*arb.pi())
    return p+c(p,p)-c(2*p/5,p)-c(3*p/5,p)


def check(data):
    from interp import continuum
    chains(data)
    n=sum(discrete(data,r) for r in data['rows'])
    print('PASS BH states',n,'profiles',len(data['rows']),flush=True)
    continuum(data)

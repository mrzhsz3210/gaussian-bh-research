"""Two-peer residual prices for downward derivative bounds in six tests."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement as cr,product
from math import comb
from flint import arb,ctx

assert __debug__
ctx.prec=96
scale=1200
qhi=F(501,10000)
pgrid={4:[6220,8501,10857,14088,14396,18025,20984,100000],
       5:[8501,14088,18025,20984,100000]}
ngrid=[835,1670,2505,3340,100000]
prices={
 (4,0):([1200,1200,1481,1700,1800,1800,1800,1800,
         2400,2681,1100,1300,1000,800,600,
         2961,1281,1200,600,320,320,
         1400,1200,600,200,100,
         1200,600,200,0,
         600,200,0,
         200,0,0],[]),
 (4,1):([3600,3046,3046,3046,3046,3046,3046,3046,
         3600,3600,2400,2400,2400,2400,2400,
         3600,2400,400,400,0,0,
         2400,400,400,0,0,
         1600,400,0,0,
         400,0,0,
         0,0,0],
        [0,555,555,555,555,555,1200,200,0,0,
         1800,3600,1000,100,0,1800,2400,1000,100,0,
         1800,1000,2200,100,0,1800,1000,1000,100,0,
         1800,300,300,500,0,1800,0,0,0,0]),
 (5,0):([200,200,400,400,400,761,346,200,110,400,200,0,200,0,0],[]),
 (5,1):([0,279,400,400,400,958,340,0,0,400,0,0,0,0,0],
        [400,400,400,400,400,400,1200,122,122,122,
         400,400,740,61,0,400,400,540,679,0,400,0,0,0,0])}

def options(n,N,d):
    def z(i,q):
        return (1-arb(i*q)/30000).erfinv()*arb(2).sqrt()
    out=[]
    m=6-n
    for k,s,a,g in product(range(2,7),range(1,n),range(m+1),range(1,m+1)):
        if not (a<=g<=d<=N+g and s+1+g<=k<=n+g and k>d):continue
        r=s+a
        loss=g-F(k*a,r)
        if loss<=0:continue
        delta=z(r,501)**2-z(k,499)**2
        assert delta>0 and r<=4
        p=next(t for t in pgrid[n] if (delta/2).sqrt().erfc()*50000<t)
        out.append((s,p,r*835,loss))
    return out

def discrete(n,N):
    p,q=pgrid[n],ngrid
    assert all(u==sorted(set(u)) and 0<u[0] and u[-1]==100000 for u in [p,q])
    PP,PN=prices[n,N]
    W=dict(zip(cr(p,2),PP,strict=True))
    B=dict(zip(product(p,q if N else []),PN,strict=True))
    h=[options(n,N,d)for d in range(1,7-n)]
    count=0
    for I,J in product(cr(p,n-1-N),cr(q,N)):
        loss=sum(max([F(0)]+[v for s,a,b,v in group
                          if sum(i<=a for i in I)+sum(j<=b for j in J)>=s])for group in h)
        total=sum(W[k]for k in combinations(I,2))+sum(B[k]for k in product(I,J))
        assert total>=scale*loss
        count+=1
    print(n,N,'states',count,flush=True)
    return W,B

def bound(p,q,W,M):
    # Integral of the first derivative, with a bounded-variation trapezoid remainder.
    def price(i,j):
        return W[i,j]if (i,j)in W else W[j,i]
    start=0
    for i,j in product(range(len(p)),range(len(q))):
        l=max(p[i-1]if i else 0,q[j-1]if j else 0)
        start+=price(p[i],q[j])*max(0,min(p[i],q[j])-l)
    D={}
    for (i,j),(k,l) in product(zip(p,p[1:]),zip(q,q[1:])):
        key=min(i,k),max(i,k)
        D[key]=D.get(key,0)+price(i,k)-price(j,k)-price(i,l)+price(j,l)
    z={i:(1-arb(i)/50000).erfinv()*arb(2).sqrt()for i in set(p+q) if i<100000}
    terms=[((z[i]+z[j])**2/4,0 if i==j else (z[i]-z[j])**2/4,d)for (i,j),d in D.items()if d]
    # w(0)=0 for distinct cuts, w(0)=exp(-z_i^2/2)/2 for equal cuts, w(1)=0.
    prev=sum((-(z[i]**2)/2).exp()*d/2 for (i,j),d in D.items() if i==j)
    curr=arb(start)/100000
    peak=curr
    for t in range(1,M+1):
        value=0
        if t<M:
            c=(arb(t)/M).cos_pi()
            u,v=-1/(1+c),-1/(1-c)
            value=sum((u*a+v*b).exp()*d for a,b,d in terms)/2
        curr=curr-(prev+value)/(2*M)
        peak=peak.max(curr)
        prev=value
    amount=(peak+arb(3*sum(abs(d)for d in D.values()))/(4*M))/scale
    upper=int((amount.upper()*10**7).upper().ceil().unique_fmpz())
    assert amount*10**7<upper
    return F(upper,10**7)

def main():
    for n,D in [(4,F(46,100)),(5,F(3386,10000))]:
        m=6-n
        for N in range(n):
            if N<=1:
                W,B=discrete(n,N)
                p=pgrid[n]
                M=65536 if N==0 else 8192
                a=bound(p,p,W,M)
                b=bound(p,ngrid,B,M)if N else 0
                print(n,N,'prices',a,b,'grid',M,flush=True)
                loss=comb(n-1-N,2)*a+N*(n-1-N)*b
            else:
                a,b=(F(16873,50000),F(2839,60000))if n==4 else (F(160159,1200000),F(167,9600))
                loss=(n-1-N)*a+N*b
            slope=F(n,6)*(loss+N*m*qhi)
            assert slope<D
            print(n,N,'slope',slope,'below',D,flush=True)
        U=F(50089916,10**9) if n==4 else F(28853,576000)
        step=F(367 if n==4 else 384,10**7)
        margin=F(5014534,10**8)-U-(F(21,20)+D)*step
        assert margin>0
        print('PASS',n,'left',F(1,20)-step,'margin',margin,flush=True)

if __name__=='__main__':main()

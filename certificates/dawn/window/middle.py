"""Critical limit with iid residuals. Middle range 8/25 <= D <= 7/2.
Monotone sums over order statistics, using real Arb balls only.
"""
from large import arb,beta,cdf,peak,scale,comb
from functools import cache
assert __debug__
ZERO=arb(0)

@cache
def grid(g):
    return [arb(z)/g for z in range(-5*g,5*g+1)]

@cache
def weights(g):
    points=grid(g)
    laws={}
    for n in range(2,43):
        prev=None
        rows=[[] for _ in range(n-1)]
        for x in points:
            a=cdf(x)
            b=1-a
            u=ZERO
            line=[]
            for j in range(n-1):
                u+=comb(n-1,j)*a**(n-1-j)*b**j
                line.append(u)
                if prev is not None:rows[j].append(u-prev[j])
            prev=line
        laws[n]=rows
    return laws

def data(D,g):
    # First index represents k=1. Negative part is used only from k=2.
    points=grid(g)
    a=[cdf(z-D) for z in points]
    b=[cdf(-z) for z in points]
    c=[(D*(z-D/2)).exp() for z in points]
    h=[(D+arb(1)/10-z).max(ZERO) for z in points]
    P=[];Q=[];M=[]
    for k in range(1,43):
        root,cap=peak(D,k)
        M.append(cap)
        beta0=beta(k)/D
        pv=[];ps=[];nv=[];ns=[]
        for i,z in enumerate(points):
            F=cdf(z+beta0-D)-a[i]+c[i]*((k+1)*cdf(-z-beta0)/k-b[i])
            if z<=root:
                pv.append(F);ps.append(F*h[i])
                nv.append(ZERO);ns.append(ZERO)
            elif z>root:
                pv.append(cap);ps.append(cap*(D+arb(1)/10-root).max(ZERO))
                nv.append(cap-F);ns.append(F*h[i])
            else:raise ArithmeticError('unresolved peak')
        P.append((pv,ps))
        # Above the last grid point, the positive part of -g is at most cap.
        Q.append((nv+[cap]*(10*g+2),ns+[ZERO]*(10*g+2)))
    return P,Q,M

def upper(g,n,P,Q,M,D,one=False):
    PM=weights(g)[n]
    value=M[0] if one else M[0]/2
    slope=ZERO
    for j,row in enumerate(PM,1):
        cut=(arb(n+1)/(j+2)).log()*g/D
        ix=0 if n==j+1 else int(cut.upper().ceil().unique_fmpz())
        assert cut<=ix and 0<=ix<=10*g
        loss=ZERO
        lr=ZERO
        gain=ZERO
        gr=ZERO
        f,r=P[j-1]; t,w=P[j]
        m,u=Q[j]
        for i,pr in enumerate(row):
            loss+=pr*(2*f[i] if one else f[i]+t[i])
            lr+=pr*(2*r[i] if one else r[i]+w[i])
            gain+=pr*m[i+ix+1]
            gr+=pr*u[i+ix+1]
        # The sum of the grid masses is less than one; pay both tails.
        value+=gain+(1-sum(row))*M[j]-loss/2
        slope+=gr+lr/2
    return n*value,n*slope

def run(first,last,g,one=False):
    a=first
    count=0
    laws=weights(g)
    while a<last:
        D=arb(a)/scale
        P,Q,M=data(D,g)
        cells=[upper(g,n,P,Q,M,D,one) for n in laws if not one or n<=19]
        step=min(100000,last-a)
        for n,(u,v) in enumerate(cells,2):
            assert u<1 and v>0,(n,a,u,v)
            step=min(step,max(1,int(.95*float((1-u)/v)*scale)))
        b=a+step
        assert a<b<=last and step<=100000
        score=[u+v*step/scale for u,v in cells]
        assert all(t<1 for t in score)
        print('row',a,b,g,'upper',max(score,key=lambda s:float(s.upper())).str(10),flush=True)
        a=b
        count+=1
    print('PASS band',first,last,g,'rows',count,flush=True)

if __name__=='__main__':
    run(320000,3500000,40)
    print('PASS D in [8/25,7/2], n=2..42')

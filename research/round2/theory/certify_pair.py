"""K=4, q=1/20. Three pair tables, no trivariate quadrature or floating point LP."""
from itertools import product
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
import numpy as np
from flint import arb, ctx

S, N, SUB = 10**6, 8192, 16
LIMIT = 399*S//100
ctx.prec = 88
W = [[24,21,23,24,24], [21,18,13,12,11], [23,13,8,4,0],
     [24,12,4,0,-8], [24,11,0,-8,-16]]
V = [[0,0,0,0,0], [3,3,3,3,3], [8,8,8,5,4],
     [12,9,9,9,0], [20,14,8,8,8]]
PAIRS = [(1,2), (0,2), (0,1)]


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def oracle(bins):
    b = sorted(bins)
    if any(x<=j for j,x in enumerate(b,1)):
        return F(1)
    s = max([0]+[j for j,x in enumerate(b,1) if x<=j+1])
    return F(s,s+1)


def pointwise():
    for bins in product(range(1,6), repeat=3):
        i,j,k = [x-1 for x in bins]
        H = oracle(bins)
        require(24*H <= W[i][j]+V[i][k]+V[j][k], ('tied', bins))
        pair = cross = pivot = F(0)
        direct = []
        for a,b in PAIRS:
            x,y = sorted((bins[a],bins[b]))
            pair += oracle((x,y)) - oracle((x,)) - oracle((y,))
            cross += {(1,4):F(1,12), (1,5):F(1,3), (2,4):F(1,24), (2,5):F(1,6)}.get((x,y),0)
            direct.append({(1,4):F(1,4), (2,4):F(1,8), (3,4):F(3,8), (4,4):F(3,8)}.get((x,y),0))
            if bins[3-a-b] == 4:
                pivot += {(1,4):F(1,4), (2,4):F(1,8), (3,4):F(3,8), (4,4):F(1,4),
                          (2,3):F(1,12), (3,3):F(1,12)}.get((x,y),0)
        require(H <= cross + sum(F(1,3) if x<=3 else F(1,4) if x==4 else 0 for x in bins), ('near',bins))
        for d in product((0,1), repeat=3):
            extra = H - sum(oracle((x,)) for x in bins) - pair
            for a,b in PAIRS:
                if bins[3-a-b]==1 and d[3-a-b]:
                    extra -= F(int(max(bins[a],bins[b])<=3)-int(bins[a]==bins[b]==4),2)
            # Any edge pays for positive residual 111,112 cells; use symmetry of its marginal.
            for a,b in PAIRS:
                if sum(d) == 0:
                    fee = F(int(bins[a]==1 and bins[b]<=2)+int(bins[b]==1 and bins[a]<=2),2)
                elif sum(d) == 1:
                    if d[a]:
                        a,b = b,a
                    fee = F(int(bins[a]==1 and bins[b]<=2),2)
                else:
                    fee = F(0)
                require(extra <= fee + min(sum(direct)-max(direct),pivot), ('residual',bins,d,extra))


def up(x):
    return int((S*x).upper().ceil().unique_fmpz())


def down(x):
    return -up(-x)


def cdf_grid(z,h):
    # C_ij(t) for t = angle/pi. The derivative is -exp(-a/(1+rho)-b/(1-rho))/(2h).
    # Uniform midpoint error for any prefix is <= max(exp)/(2h)/(N*SUB), by unimodality.
    n = N*SUB
    factor = 1/(2*h*n)
    err = factor*(-z[4]*z[4]/2).exp()
    lo = np.zeros((6,6,N),dtype=np.int64)
    hi = lo.copy()
    for j in range(1,5):
        lo[5,j] = hi[5,j] = lo[j,5] = hi[j,5] = j*S
    cells = [(i,j,(z[i]+z[j])**2/4,(z[i]-z[j])*(z[i]-z[j])/4)
             for i in range(1,5) for j in range(i,5)]
    totals = [arb(i) for i,j,a,b in cells]
    for k in range(N):
        for l,(i,j,a,b) in enumerate(cells):
            hi[i,j,k] = hi[j,i,k] = up(totals[l]+err)
        for v in range(k*SUB,(k+1)*SUB):
            rho = (arb(2*v+1)/(2*n)).cos_pi()
            left,right = -1/(1+rho),-1/(1-rho)
            for l,(i,j,a,b) in enumerate(cells):
                totals[l] -= (a*left+b*right).exp()*factor
        for l,(i,j,a,b) in enumerate(cells):
            lo[i,j,k] = lo[j,i,k] = down(totals[l]-err)
    return lo,hi


def geometry(z,h):
    norm = (2*arb.pi()).sqrt()
    width = up((z[4]-z[3])/norm)
    sines = [max(0,down((arb(i)/(2*N)).sin_pi())) for i in range(2*N+1)]
    top = [up((arb(i)/N).sin_pi()) for i in range(N+1)]
    e = {j: (-z[j]*z[j]/2).exp()/(h*norm) for j in z}
    g = np.zeros((2,N+1),dtype=np.int64)
    g[:,0] = S
    for i in range(1,N//2):
        coef = 1/((arb(i)/N).tan_pi()*arb(8).sqrt())
        for m in (1,2):
            diff = e[m]*(m+1)/m-e[m+1]
            g[m-1,i] = min(S,up((coef*diff).erf()))
    return g,sines,top,width


def compressed_table(lo,hi,floor=0):
    M = hi[1:,1:]+hi[:-1,:-1]-lo[1:,:-1]-lo[:-1,1:]
    L = lo[1:,1:]+lo[:-1,:-1]-hi[1:,:-1]-hi[:-1,1:]
    # W[4][4]+2*V[4][4] = 0. Center before applying weights so that
    # the unused cell m55 (which diverges in the tail) has coefficient zero.
    def mat(C):
        return sum(w*(M if w>=0 else L)[i,j] for i,j in product(range(5),repeat=2)
                   if (w := C[i][j]-C[4][4]))
    a,b,c,d,_ = M
    t = (4*a[3]+2*b[3]+6*c[3]+3*d[3]+7)//8
    u = (6*a[3]+3*b[3]+9*c[3]+3*d[3]+2*b[2]+c[2]+11)//12
    v = (2*a[3]+8*a[4]+b[3]+4*b[4]+11)//12
    first = np.maximum(hi[1,3],floor)
    dis = (M[1,2]+2*M[2,2]+2)//3-lo[1,2]
    strong = lo[2,2]//2+L[2,1]+L[2,2]-S
    weak = (hi[2,4]+1)//2+hi[3,4]-lo[2,4]
    table = np.array([dis,hi[1,2],first,t,u,v,mat(W),mat(V),-strong,weak])
    return table


def prepare():
    h = arb(1)/80
    z = {j: (2*j*h-1).erfinv()*arb(2).sqrt() for j in range(1,5)}
    return compressed_table(*cdf_grid(z,h),S//20), *geometry(z,h)


def check(table,g,sines,top,width,scaled=False):
    @lru_cache(None)
    def read(x,y):
        # Closed bins and binary tree make extrema over any interval inexpensive.
        return tuple(int(v) for v in table[:,x:y].max(axis=1))

    def box(lo,hi):
        a,b,c=lo
        A,B,C=hi
        if A<b or B<c or A<c or a>B+C or (not scaled and a+b+c>2*N):
            return 'infeasible'
        m=[read(t,u) for t,u in zip(lo,hi)]
        if m[0][5]+m[1][5]+m[2][5] <= LIMIT - 15*S//4:
            return 'near'
        if m[0][7]+m[1][7]+m[2][6] <= 24*LIMIT:
            return 'tied'
        p=min(t[1] for t in m)
        cost=sum(t[0] for t in m)+p
        tt=sum(t[3] for t in m)-max(t[3] for t in m)
        if cost+tt <= LIMIT - 9*S//2:
            return 'direct'
        l=a+b+c
        h=A+B+C
        if scaled:
            det=4*sines[l] if A<N else 0
        else:
            det=4*min(sines[l],sines[min(2*N,h)])
        for i in range(3):
            x,y=lo[i],hi[i]
            left=sines[max(0,l-x-y)]
            det*=left if scaled else min(left,sines[min(2*N,h-x-y)])
        if det:
            root=isqrt(det)
            uu=0
            for x,y,t in zip(lo,hi,m):
                sn=top[y] if scaled else (S if x*2<=N<=y*2 else max(top[x],top[y]))
                uu+= min(t[4],(t[4]*width*sn+root-1)//root)
            tt=min(tt,uu)
        rhs=6*(9*S//2-LIMIT+cost+tt)
        if rhs<=0:return 'density'
        first=sum(t[2] for t in m)
        eta=np.array([S-first+t[2] for t in m],dtype=np.int64)
        double=np.array([-m[2][8]-m[1][9],-m[2][8]-m[0][9]],dtype=np.int64)
        step=max(8,min(64,max(y-x for x,y in zip(lo,hi))//4))
        X=np.arange(0,N//2,step,dtype=np.int64)[:,None]
        for i in range(3):
            h=np.array([lo[3-i-j] if i!=j else 0 for j in range(3)],dtype=np.int64)
            alpha=np.maximum(X,h-X-step)
            z=eta-g[0,alpha]
            fees=np.clip(z+p,0,p)
            gain=3*(np.maximum(0,z).sum(axis=1)+fees.sum(axis=1)-fees.min(axis=1))
            gain+=4*np.maximum(0,double-g[1,alpha[:,:2]]).max(axis=1)
            if gain.min()<rhs:return None
        return 'coupling'

    counters=Counter()
    stack=[((0,0,0),(N,N,N))]
    while stack:
        lo,hi=stack.pop()
        tag=box(lo,hi)
        if tag:
            counters[tag]+=1
            continue
        i=max(range(3),key=lambda i:hi[i]-lo[i])
        require(hi[i]-lo[i] > 1, ("unresolved",lo,hi))
        mid=(lo[i]+hi[i])//2
        stack.append((lo,hi[:i]+(mid,)+hi[i+1:]))
        stack.append((lo[:i]+(mid,)+lo[i+1:],hi))
    return counters


if __name__ == "__main__":
    pointwise()
    print("Pointwise bounds verified for 125 triples and 8 subsets.")
    print("Terminal boxes:", dict(check(*prepare())))
    print("PASS q=1/20, FDR/(q/4) <=", F(LIMIT,S))

"""Four true nulls with 3+1 multiplicities; two monotone alternatives."""
from cluster import (Q,arb,np,PI,SQRT2,M,R,ROOTS,EXPENSE,Endpoint,normal,rational,
                     upward,perf_counter,product)
from functools import lru_cache

assert __debug__
def weighted_tv():
    # Upper linear envelopes of the conditional difference on right half-lines.
    assert arb(1)/(2*PI).sqrt()<arb(399)/1000
    k=arb(331)/1000
    a=(arb(5)/4).log()
    t=(-2*(k*(2*PI).sqrt()).log()).sqrt()
    d=t+(t*t+2*a).sqrt()
    assert normal(d/2-a/d)-arb(5)/4*normal(-d/2-a/d)<k*d

def prices():
    def term(i,j,x):
        return (-10*(i<=3)*(x<=4)+5*(j==1)-10*(j==3)
                +10*((j==2)-(j==1))*(x<=2)+10*((j==3)-(j==1))*(x<=3))
    data=np.empty((11,7,7),dtype=np.int64)
    for i,j in product(range(1,8),repeat=2):
        row=[]
        for x,y in product(range(1,8),repeat=2):
            s=sorted([i]*3+[j,x,y])
            r=max([0]+[k for k,v in enumerate(s,1) if v<=k])
            v=(3*(i<=r)+(j<=r))*(600//(r or 1))
            row.append((v,term(i,j,x)+term(i,j,y)))
        for k in range(11):
            data[k,i-1,j-1]=max(v-k*w for v,w in row)
    assert np.max(abs(data))<2000 and np.all(data[:,6,6]==0)
    base=data[:,:,6].sum(axis=1)+data[:,6,:].sum(axis=1)
    diff=np.diff(np.diff(data,axis=1),axis=2).reshape((11,36))
    assert np.max(abs(diff))<8000
    return base*R,np.minimum(diff,0).T,np.maximum(diff,0).T,np.arange(11)*20
BASE,NEG,POS,LAM=prices()

@lru_cache(32)
def coefficients(small,r):
    """Angular coefficient K and univariate shift quantities A."""
    if small and not r:
        z=None
        K=arb(36)/(2*PI).sqrt()
        D=3*arb(3).log()
    else:
        z=1/rational(r).sqrt() if small else None
        h=normal(-z)/6 if small else rational(r)/6
        x=lambda k:-SQRT2*(2*k*h).erfcinv()
        p=lambda k:(-x(k)**2/2).exp()/(arb(2)*PI).sqrt()/h
        K=p(3)*(12/z if small else PI)/(2*PI).sqrt()
        D=(3*p(1)-p(3))*(z if small else 1)
    assert 0<K<32 and D>0
    V=[]
    for j in range(M+1):
        if j==0:
            V.append(8*R)
            continue
        if small and z is None:
            bound=D*M/(12*j)
        else:
            a=arb(12)*j/(M*z) if small else PI*j/M
            if (small and a>=PI/2) or (not small and 2*j>=M):
                V.append(0)
                continue
            assert a<PI/2
            bound=D/(z if small else 1)/a.tan()
        V.append(min(8*R,upward(R*bound)))
    return upward(K*R/M),np.array(V,dtype=np.int64)

def gate(small,l,r):
    left,LV=coefficients(small,l)
    right,RV=coefficients(small,r)
    K,V=(right,LV) if small else (left,RV)
    assert 0<K<33*R/M and np.all((V>=0)&(V<=8*R))
    B=np.minimum(2*R,(399*V+999)//1000)
    # After index j0, the discrepancy bound L reaches its cap 3.
    # There B is nonincreasing; only the first index of this tail is needed.
    assert np.all(V[:-1]>=V[1:])
    out=np.empty(M,dtype=np.int64)
    for k in range(M):
        lo=k//2
        hi=min(M,(k+(3*R+K-1)//K)//2+1)
        idx=np.arange(lo,hi+1)
        L=np.minimum(3*R,K*(2*(idx+1)-k))
        L[idx==M]=3*R
        vals=np.minimum(np.minimum(B[idx],L),(1986*V[idx]+1000*L+6999)//7000)
        out[k]=vals.max()
    return out

def check(left,right):
    assert left.r<right.r and left.small==right.small
    lo,hi=(right,left) if left.small else (left,right)
    lower=lo.C-lo.E
    upper=hi.C+hi.E
    if left.small:lower[-1]=np.minimum(lower[-1],0)
    reference=max(6*R,6*R+int((lower[:,-1]-2*upper[:,17]).max()))
    if not left.small and left.r>=Q(1,2):
        reference=max(reference,int((18-6/left.r)*R))
    assert 6*R<=reference<=18*R
    val=BASE+lower@NEG+upper@POS
    g=gate(left.small,left.r,right.r)
    cost=np.maximum(val[:-1],val[1:])+(g[:,None]-R//2)*LAM
    return 600*reference-int(cost.min(axis=1).max())

def run(small,ends):
    t=perf_counter()
    n=0;worst=1<<60
    def walk(left,right,depth):
        nonlocal n,worst
        g=check(left,right)
        if g>0:
            n+=1
            worst=min(worst,g)
            print('PASS',int(small),left.r,right.r,g,flush=True)
            return
        assert depth<18,(left.r,right.r,g,left.E.max(),right.E.max())
        middle=Endpoint(small,(left.r+right.r)/2)
        walk(left,middle,depth+1)
        walk(middle,right,depth+1)
    walk(Endpoint(small,ends[0]),Endpoint(small,ends[1]),0)
    print('TOTAL',int(small),n,'min margin',worst,'units h /',600*R,
          'elapsed',round(perf_counter()-t,2),flush=True)

if __name__=='__main__':
    weighted_tv()
    run(True,[Q(0),Q(1,4)])
    run(False,ROOTS)
    print('PASS 3+1 on (0, 63/100], endpoints and midpoints',*EXPENSE)


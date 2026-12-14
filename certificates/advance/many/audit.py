"""Independent audit via multiplicity groups and lower tails, no packed digits or LP."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb, lcm
from pathlib import Path

assert __debug__
here=Path(__file__).resolve().parent
small=defaultdict(list)
many=defaultdict(list)
for line in (here.parent/'smallrep'/'weights.txt').read_text().splitlines():
    n,K,p,*v=map(int,line.split())
    assert len(v)==n and K==sum(v)
    small[n].append((F(p,10**6),v))
for line in (here/'weights.txt').read_text().splitlines():
    w,*v=map(int,line.split())
    assert w>0
    many[len(v)].append((w,v))
assert sorted(small)==list(range(4,12)) and sorted(many)==list(range(12,32))

def threshold(n):
    if n<10:
        return [2,3,7,11,16,20,25,30,36][n-1]
    a=n//2
    return n+a*(a+1)+1 if n%2==0 else n+(a+1)**2

def exclusion(n,K):
    if n<3:
        assert K==n+1
        return
    M=K-n
    if n<=10:
        assert sum(F(n,r) for r in range(1,M+1))>K-1
        return
    j=(n-1)//2
    assert 2*(M-(n-j-1))+n-2>K-1
    # Count lost subsets by the first unavailable 1 (adjacent Pascal differences).
    lower=sum(F(n*comb(n-2-k,j-1),M-k) for k in range(n-j))
    assert (j+1)*lower>comb(n,j)

def law(n,K,explicit=False):
    if n==1:return [(F(1),[2])]
    if n==2:return [(F(1),[1,2])]
    if n==3:return [(F(3,4),[5,1,1]),(F(1,4),[3,2,2])]
    if n<=11:return small[n]
    M=K-n+1
    tail=[(F(n,M),[M]+[1]*(n-1))]
    for k in range(1,n-1):
        tail.append((F(n,(M-k)*(M-k+1)),[M-k]+[1]*(n-1-k)+[2]*k))
    remainder=1-sum(m for m,_ in tail)
    if n<32 and not explicit:
        den=sum(m for m,_ in many[n])
        return tail+[(remainder*m/den,v) for m,v in many[n]]
    b=[max(2,(3*n)//(2*i)) for i in range(1,n)]
    t=K-sum(b)
    if n>=32:
        assert t>=3*n and M-n+2>3*n
    return tail+[(remainder-F(2,3),[M-n+1]+[2]*(n-1)),(F(2,3),[t]+b)]

def subset_counts(v):
    # A state (j,s) counts j-subsets with total s.
    hist={(0,0):1}
    for w,freq in Counter(v).most_common()[::-1]:
        nxt=defaultdict(int)
        for m in range(freq+1):
            coef=comb(freq,m)
            for (j,s),c in hist.items():
                nxt[j+m,s+m*w]+=c*coef
        hist=nxt
    return hist

def verify(n,K,laws):
    assert sum(p for p,_ in laws)==1
    L=lcm(*(p.denominator for p,_ in laws))
    dist=[defaultdict(int) for _ in range(n+1)]
    for p,v in laws:
        assert len(v)==n and sum(v)==K and min(v)>0 and p>0
        w,rem=divmod(L*p.numerator,p.denominator)
        assert rem==0
        for (j,s),num in subset_counts(v).items():dist[j][s]+=num*w
    worst=F(1)
    for j in range(1,n+1):
        den=L*comb(n,j)
        row=dist[j]
        assert sum(row.values())==den
        assert sum(k*v for k,v in row.items())==K*L*comb(n-1,j-1)
        assert min(row)>=j and max(row)<=K-n+j
        assert all(dist[n-j].get(K-k)==c for k,c in row.items())
        failures=0
        for r in range(j,K-n+j+1):
            residual=(r-j)*den-r*failures
            assert residual>=0,(n,j,r,F(residual,den*r))
            if r>j and j<n and residual*worst.denominator<den*r*worst.numerator:
                worst=F(residual,den*r)
            failures+=row.get(r,0)
        assert failures==den
    return worst if n>1 else 'trivial'

if __name__=='__main__':
    assert sum(F(1,t) for t in range(1,32))<F(403,100)
    total=0
    for n in range(1,65):
        K=threshold(n)
        exclusion(n,K)
        laws=law(n,K)
        gap=verify(n,K,laws)
        print('PASS',n,K,len(laws),n*(K-n+1),'min gap',gap)
        total+=n*(K-n+1)
        if n in [3,11,31,64]:
            print('Cumulative constraints:',total)
            if n==31:
                expected=[f'PASS n {j} K {threshold(j)} laws {len(law(j,threshold(j)))} checks {j*(threshold(j)-j+1)} K-1 impossible' for j in range(12,32)]
                assert (here/'check.txt').read_text().splitlines()==expected
                print('Agrees with check.txt at all 20 thresholds')
    print('PASS feasibility and preceding-dimension exclusions, n = 1..64')
    for n in (29,30,31):
        K=threshold(n)
        verify(n,K,law(n,K,True))
    print('Explicit large-n law also works for 29..31')
    candidates=law(28,239,True)
    probability=sum(p*sum(t>=81 for t in v)/28 for p,v in candidates)
    assert probability==F(1,84) and F(1,81)-probability==F(1,2268)
    print('Stress test outside stated range: explicit law fails at n=28, j=1, r=81 by 1/2268')

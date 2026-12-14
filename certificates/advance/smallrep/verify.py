"""Exact verification of both sides of the exchangeable replication thresholds."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path

assert __debug__
Q=10**6
data=defaultdict(list)
for line in Path(__file__).with_name('weights.txt').read_text(encoding='ascii').splitlines():
    n,K,p,*v=map(int,line.split())
    assert len(v)==n and sum(v)==K and min(v)>=1 and p>0
    data[n,K].append((p,v))
assert sorted(n for n,K in data)==list(range(4,12))

def lower(n,K):
    """Contradiction at K via harmonic or zero-count constraint."""
    M=K-n+1
    h=sum(F(n,i) for i in range(1,M+1))-K
    if h>0:
        return f'harmonic excess {h}'
    for j in range(1,n):
        b=F(0)
        for k in range(n-j):
            assert 2*(M-k)+n-2>K
            mass=F(n,M-k)-(F(n,M-k+1) if k else 0)
            b+=mass*F(comb(n-1-k,j),comb(n,j))
        gap=b-F(1,j+1)
        if gap>0:
            return f'j={j} zero-count excess {gap}'
    raise AssertionError((n,K))

def upper(n,K):
    d=K-n
    pool=data[n,K]
    assert sum(p for p,v in pool)==Q
    atoms=sum(p for p,v in pool if max(v)==d+1)
    assert atoms*(d+1)>=n*Q
    smallest=F(1)
    for j in range(1,n+1):
        hist=[0]*(K+1)
        for p,v in pool:
            for sub in combinations(v,j):
                hist[sum(sub)]+=p
        den=Q*comb(n,j)
        assert sum(hist)==sum(hist[j:j+d+1])==den
        tail=0
        for r in range(j+d,j-1,-1):
            tail+=hist[r]
            assert tail*r>=den*j,(n,K,j,r)
            if r>j and j<n:
                smallest=min(smallest,F(tail,den)-F(j,r))
    return len(pool),n*(d+1),smallest

total=types=0
for n,K in sorted(data):
    size,count,gap=upper(n,K)
    total+=count
    types+=size
    print(f'n={n} K={K} types={size} tests={count} min_nontrivial_gap={gap}')
    print(f'  K={K-1} impossible, {lower(n,K-1)}')
print(f'PASS n=4..11, {types} types, {total} inequalities, 8 strict exclusions')

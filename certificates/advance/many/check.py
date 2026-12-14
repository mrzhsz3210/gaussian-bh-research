"""Integer verification of every subset-size and rank constraint for n=12,...,31."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path

rows=defaultdict(list)
for line in Path(__file__).with_name('weights.txt').read_text(encoding='ascii').splitlines():
    w,*v=map(int,line.split())
    rows[len(v)].append((w,v))
assert __debug__ and set(rows)==set(range(12,32))

def verify(n):
    M=(n+1)**2//4+2-n%2
    K=M+n-1
    # At M-1 the required singleton tail forces too many 1's.
    j=(n-1)//2
    prev=M-1
    assert prev>2*(n-1-j)+1
    loss=sum((Q(n,prev-k)-(Q(n,prev-k+1) if k else 0))*comb(n-1-k,j)
             for k in range(n-j))
    assert loss*(j+1)>comb(n,j)
    p=Q(0)
    laws=[]
    for k in range(n-1):
        t=Q(n,M-k)
        laws.append((t-p,[M-k]+[2]*k+[1]*(n-1-k)))
        p=t
    W=sum(w for w,_ in rows[n])
    laws.extend(((1-p)*w/W,v) for w,v in rows[n])
    assert sum(a for a,v in laws)==1
    L=lcm(*(a.denominator for a,v in laws))
    # Encode the coefficient of x^j y^r as the base 2^32 digit at j*(K+1)+r.
    # There are at most C(n,j)<2^n subsets at a fixed j.
    totals=[[0]*(K+1) for _ in range(n+1)]
    for a,v in laws:
        assert a>0 and sum(v)==K and min(v)>0 and len(v)==n
        c=int(a*L)
        word=1
        for x in v:
            word+=word<<(32*(K+1+x))
        coeffs=word.to_bytes(4*(n+1)*(K+1),'little')
        for i,row in enumerate(totals):
            for r in range(K+1):
                start=4*(i*(K+1)+r)
                row[r]+=c*int.from_bytes(coeffs[start:start+4],'little')
    for j in range(1,n+1):
        den=comb(n,j)*L
        counts=totals[j]
        assert sum(counts)==den and sum(counts[:j])==0 and sum(counts[M+j:])==0
        good=0
        for r in range(M+j-1,j-1,-1):
            good+=counts[r]
            assert r*good>=j*den,(n,j,r)
    print('PASS n',n,'K',K,'laws',len(laws),'checks',M*n,'K-1 impossible')
for n in sorted(rows):
    verify(n)

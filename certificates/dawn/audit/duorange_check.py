"""Audit the frozen coverage log and the two BH price arrays independently."""
from itertools import product
from pathlib import Path
from duorange import prices, N, P, cdf, arb

assert __debug__
T,W = prices()


def value(table,i,j):
    return sum(c*((i<=a and j<=b)+(j<=a and i<=b))//2
               for (a,b),c in table.items())


b = (0,60,60,30,30,0,0,0)
t = (0,60,60,40,30,0,0,0)
for i,j,x,y in product(range(1,8), repeat=4):
    bins = sorted((i,i,j,j,x,y))
    r = max((k for k,u in enumerate(bins,1) if u<=k),default=0)
    f = 60*sum(k<=r for k in (i,i,j,j))//max(1,r)
    assert f <= t[i]+t[j]+value(T,i,j)
    adjust = (10*((i==3)+(j==3))-12*((i<=2)+(j<=2)))*((x<=3)+(y<=3))
    assert f <= b[i]+b[j]+value(W,i,j)+adjust
print('PASS 2401 discrete states')

q = N//1000
total = cells = 0
minimum = 10**30
lines = Path(__file__).with_name('duorange.log').read_text().splitlines()
for line in lines[:-1]:
    stop = min(5*q//4,2*N//3)
    n = 32768 if q<N//50 else 16384
    start = q
    count = 0
    while q<stop:
        q = min(stop,q+q//(200 if q<N//200 else 100))
        count += 1
    gap = int(line.split()[-1])
    assert gap>0 and line == f'PASS {start} {q} n {n} slabs {count} margin {gap}'
    minimum = min(gap,minimum)
    total += count
    cells += n*count
assert q == 2*N//3 and minimum == 231769328
assert lines[-1] == f'PASS denominator {N} slabs {total} angle cells {cells}'
assert (total,cells) == (830,21479424)
assert cdf(arb(-4)) < arb(1)/6000
assert arb(2).sqrt()*arb.pi().sqrt() < arb(251)/100
assert minimum*10**7 > 360*P*8*5
print('PASS coverage and near-pair constants', total,cells,minimum)

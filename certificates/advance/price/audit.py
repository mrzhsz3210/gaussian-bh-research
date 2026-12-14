"""Independent input layout and output checks for the price certificate."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement,product
from pathlib import Path
import numpy as np

assert __debug__
A,L,P,Q,E=16384,65536,2**30,2**27,2048
file=Path('../one/prices.txt')
lines=file.read_text().splitlines()
prices=np.array([[int(t) for t in row.split()] for row in lines[1:]],dtype=np.int64)
n=int(lines[0])
assert 1<=n<=12 and prices.shape==(n,58)
assert np.max(abs(prices[:,:57]))<=300000 and np.max(abs(prices[:,57]))<=1000000
assert np.all(prices[:,55]==0)
index={b:i for i,b in enumerate(combinations_with_replacement(range(6),3))}
tags=np.array([index[tuple(sorted(b))] for b in product(range(6),repeat=3)])
v=prices[:,tags].reshape(n,6,6,6)
for i in (1,2,3):
    v=-np.diff(v,axis=i,append=0)
size=np.abs(v).sum(axis=(1,2,3))
assert max(size)<=10**7
print('Prices SHA256',sha256(file.read_bytes()).hexdigest())
print('Max L1 norm of mixed third differences',int(max(size)))

path=Path('inputs.bin')
raw=np.fromfile(path,dtype='<i8')
assert len(raw)==A+1+8*L+1+5+15*(3*A+1)
sine=raw[:A+1]
assert sine[0]==0 and sine[A//2]==Q and np.all(sine==sine[::-1]) and np.all(np.diff(sine[:A//2+1])>=0)
cdf=raw[A+1:A+8*L+2]
assert cdf[0]==P//2 and cdf[-1]==P and np.all(np.diff(cdf)>=0)
a=A+8*L+2
z=raw[a:a+5]
assert np.all(np.diff(z)>0) and min(z)>-24*Q//10 and max(z)<0
a+=5
pair=raw[a:a+15*(A+1)].reshape(15,-1)
assert np.all(np.diff(pair,axis=1)<=0)
derivative=raw[a+15*(A+1):].reshape(15,A,2)
assert np.all(derivative[:,:,0]>=0) and np.all(derivative[:,:,1]>=derivative[:,:,0])
assert np.max(derivative)<=50*65536+1
for idx,(i,j) in enumerate(combinations_with_replacement(range(1,6),2)):
    assert pair[idx,0]==i*P and abs(pair[idx,-1])<=E
    assert abs(100*int(pair[idx,A//2])-i*j*P)<=100*E
    mass=(pair[idx,:-1]-pair[idx,1:])
    assert np.all((mass+E)*A>=derivative[idx,:,0]*(P//65536))
    assert np.all((mass-E)*A<=derivative[idx,:,1]*(P//65536))
print('Inputs SHA256',sha256(path.read_bytes()).hexdigest())

rows=iter(Path('certificate.txt').read_text().splitlines())
level=32
expected=sum(c<=a+b+1 and a+b+c<64 for a,b,c in combinations_with_replacement(range(8,32),3))
total=0
while expected:
    t=next(rows).split()
    assert t[:5]==['stage',str(level),'boxes',str(expected),'children']
    total+=expected
    expected=int(t[5])
    level*=2
    assert level<=4096
for i,price in enumerate(prices,1):
    t=next(rows).split()
    assert t[:3]==['OK',str(i),'upper'] and t[4]=='target'
    y,z=int(t[3]),int(t[5])
    assert y<z==3*P*int(price[57])
    print('row',i,'certified margin in input units >=', (z-y)*10**6//(3*P),'/ 1000000')
assert next(rows)==f'PASS {n} rows denominator {3*P} boxes {total}'
assert next(rows,None) is None
print('PASS',n,'rows',total,'boxes')

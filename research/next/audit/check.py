"""Check exact level coverage, integer input layout and verifier log."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from array import array
from make_arb import A, P, Q, L, N, levels

assert __debug__ and 13 * P // N + 2*A < P//8192
path = Path('arb_inputs.bin')
print('sha256', sha256(path.read_bytes()).hexdigest())
with path.open('rb') as fp:
    def take(k):
        a=array('q')
        a.fromfile(fp,k)
        return a

    sine,normal=take(A+1),take(8*L+1)
    assert sine[0]==sine[A]==0 and sine[A//2]==Q
    assert sine==sine[::-1] and all(0<=t<=Q for t in sine)
    assert sorted(sine[:A//2+1])==list(sine[:A//2+1])
    assert normal[0]==P//2 and normal[-1]==P and sorted(normal)==list(normal)
    goals={}
    for i,l,r in levels():
        idx,g,t,*z=take(7)
        assert idx==i and abs(t-4*P/r)<1 and 3*P<g<6*P
        assert all(10*abs(x)<23*Q for x in z) and z==sorted(z)
        goals[i]=g
        for _ in range(2):
            costs=take(A//2+1)
            assert costs[0]==P and costs[-1]==0 and sorted(costs)==list(costs[::-1])
        for j in range(1,5):
            for k in range(j,5):
                pair=take(A+1)
                assert sorted(pair)==list(pair[::-1]) and pair[0]==j*P
                assert abs(pair[-1]-max(0,(j+k)*P-t))<P//8192
    assert not fp.read(1)
print('verified levels', len(goals), 'from 1/20 through 4/7')
depth=Counter()
total=0
for line in Path('certificate.txt').read_text(encoding='utf-8-sig').splitlines():
    label,idx,n,c,g=line.split()
    assert label=='OK' and goals.pop(int(idx))==int(g)
    assert int(n) in [32,64,128,256,512,1024] and int(c)>=2434
    depth[int(n)]+=1
    total+=int(c)
assert not goals
print('total', total, 'depth', dict(sorted(depth.items())))

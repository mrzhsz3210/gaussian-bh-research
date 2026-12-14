"""Labelled replay of the middle-range price inequalities. NumPy integer only."""
from pathlib import Path
from itertools import product
from functools import lru_cache
import json
import numpy as np

truth=np.array(list(product(range(6),repeat=4)),np.int64)
fdp60=[]
for alt in range(6):
    order=np.sort(np.column_stack((truth,np.full(len(truth),alt))),axis=1)
    ranks=np.arange(1,6)
    r=(ranks*(order<ranks)).max(axis=1)
    count=(truth<r[:,None]).sum(1)
    fdp60.append(count*60//np.maximum(r,1))
fdp60=np.stack(fdp60)
def block(coeff,n):
    # First and last bins interchangeable, middle bin marked.
    assert len(coeff)==21*n and all(type(z)==int and abs(z)<=300000 for z in coeff)
    x=np.empty((6,n,6),np.int64)
    k=0
    for i in range(6):
        for j in range(i,6):
            x[i,:,j]=x[j,:,i]=coeff[k:k+n]
            k+=n
    return x
@lru_cache(None)
def prices(mode,coeff,n):
    v=[block(c,6 if j<len(coeff)//2 else n) for j,c in enumerate(coeff)]
    x,y,z,w=truth.T
    if mode=='U':
        s,t=v
        assert np.array_equal(s,s.transpose(1,0,2))
        A=s[x,y,z]+s[x,y,w]+s[x,z,w]+s[y,z,w]
        B=t[x,:,y]+t[x,:,z]+t[x,:,w]+t[y,:,z]+t[y,:,w]+t[z,:,w]
        return 15*A[:,None]+10*B
    if mode=='M':
        s,t=v
        A=s[x,z,y]+s[x,w,y]+s[z,x,w]+s[z,y,w]
        return 15*A[:,None]+30*(t[x,:,y]+t[z,:,w])
    assert mode=='P'
    a,b,c,d=v
    A=a[x,z,y]+a[x,w,y]+b[z,x,w]+b[z,y,w]
    return 30*A[:,None]+60*(c[x,:,y]+d[z,:,w])
def check(data):
    assert data['S']==24000 and 0<data['cut']<16
    first,last=data['knots']
    assert len(first)==len(last)
    for cuts in (first,last):
        assert cuts[0]==0 and cuts[-1]==10**7 and all(a<b for a,b in zip(cuts,cuts[1:]))
    at=dict.fromkeys('UMP',0)
    count=0
    for row in data['rows']:
        mode=row['mode']
        ((rank,a,b),)=row['edges']
        assert rank==(3 if mode=='M' else 2)
        assert a==at[mode] and a<b<len(first)
        at[mode]=b
        # Inclusive endpoints L,H.  Low latent values force A>r*h.
        # The middle cell uses both statuses, the last forces A<=r*h.
        states=[]
        if a:states.append(range(rank,6))
        states.append(range(6))
        if b+1<len(first):states.append(range(rank))
        P=prices(mode,tuple(map(tuple,row['coeff'])),len(states))
        assert P.shape==(len(truth),len(states))
        for col,options in enumerate(states):
            for alt in options:
                assert np.all(P[:,col]>=24000*fdp60[alt])
                count+=len(truth)
    assert set(at.values())=={len(first)-1}
    prices.cache_clear()
    return count
def main():
    assert __debug__
    root=Path(__file__).resolve().parent.parent/'mid/cert'
    order=sorted((int(f.stem[4:].split('_')[0]),f)for f in root.glob('band*.json'))
    last=50000;total=0;rows=0
    for l,f in order:
        d=json.loads(f.read_text(encoding='utf-8-sig'))
        assert l==last==d['q'][0]<d['q'][1] and f.stem=='band%d_%d'%tuple(d['q'])
        total+=check(d)
        rows+=len(d['rows'])
        last=d['q'][1]
    assert last==614000
    print('PASS labelled BH replay',len(order),'bands',rows,'rows',total,'labelled inequalities')
    print('PASS exact partition [50000,614000] / 1000000, all U M P gates')
if __name__=='__main__':main()


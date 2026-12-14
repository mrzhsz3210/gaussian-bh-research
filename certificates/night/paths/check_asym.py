"""Recompute the asymmetric geometry after checking the input prices."""
import sys,os,subprocess,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from functools import lru_cache
from pricing import price,knots,Q,g
base=Path(__file__).resolve().parent
root=base.parents[1]
def cap(v,l,h,q,m):
    @lru_cache(None)
    def bound(k,d):
        c={u:Q(v[k+i],10**6)for i,u in enumerate(knots)}
        assert all(z<=0 or u==1 for u,z in c.items())
        return int((10**6*g(c,Q(d,20))).upper().ceil().unique_fmpz())
    return 2*(v[0]+v[1])+max(bound(2,l),bound(2,h))+max(0,bound(14,q))+sum(max(0,bound(26,d))for d in m)
def table(path):
    with path.open('w',encoding='ascii') as f:
        A,B=[json.loads((base/(k+'.json')).read_text()) for k in ('narrow44','tested55')]
        factors=A['factors']
        assert factors==B['factors']
        assert all(type(x)is int and 0<=x<=6 for row in factors for x in row)
        print(len(factors),file=f)
        for a,b in factors:print(a,b,4,0,file=f)
        last=12
        n=0
        for d,l,h,rows in A['rows']+B['rows'][2:]:
            assert all(type(i)is int for i in (d,l,h))
            assert last==l<h
            assert h<=20 or l>=20
            last=h
            q=44 if h<=20 else 55
            m=[44,q,q,q]
            t=[cap(price(a,b,v),l,h,q,m)for (a,b),v in zip(factors,rows,strict=True)]
            print(l,h,q,1000,55,*m,*t,file=f)
            n+=1
        assert last==44 and [r[1]for r in B['rows'][2:]][0]==20
        print('PASS',n,'bands,',len(factors),'directions',flush=True)
    return n
def generate(folder):
    sys.path.insert(0,str(base))
    from chord import build
    from surplus import build_all
    from capcurve import write_tables
    from peak import peaks
    import numpy as np
    build().astype('<i4').tofile(folder/'chord.bin')
    with open(folder/'surplus.bin','wb')as f:
        for a in build_all():a.astype('<i4').tofile(f)
    with open(folder/'capcurve.bin','wb')as f:write_tables(f)
    peaks().astype('<i4').tofile(folder/'peak.bin')
    subprocess.run([sys.executable,'-B','-c',
           'from repeats import write_more,Path;from excess import excess;import sys;'
           'p=Path(sys.argv[1]);write_more(p/"rates.bin");'
           'print(*map(excess,range(121)),file=(p/"excess.txt").open("w",encoding="ascii"))',
           str(folder)],cwd=base.parent/'six',check=True)
    print('PASS regenerated analytic tables',flush=True)
def panels(folder,n,threshold):
    exe=folder/'asym.exe'
    data=folder/'rates.bin'
    subprocess.run(['g++','-std=c++17','-O3',base/'asym.cpp','-o',exe],check=True)
    def job(i):
        stop=min(i+8,240)
        b=subprocess.run([exe,folder/'prices.txt',str(i),str(stop),'2',str(threshold),data],cwd=folder,check=True,text=True,capture_output=True)
        res=[s.split() for s in b.stdout.splitlines() if s.startswith('MAX ')]
        assert [int(j)for _,j,_ in res]==list(range(n))
        vals=[int(j)for _,_,j in res]
        if max(vals)>threshold:
            print(i,[s for s in b.stdout.splitlines()if ' best 'in s][-4:],flush=True)
        print('T',i,stop,'bound',*vals,flush=True)
        return list(range(i,stop+1,2)),vals
    with ThreadPoolExecutor(max_workers=3)as pool:
        records=list(pool.map(job,range(0,241,10)))
    assert sum([a for a,b in records],[])==list(range(0,241,2))
    maxima=list(map(max,zip(*(b for a,b in records))))
    print('TOTAL',*maxima)
    assert max(maxima)<=threshold<2000000
    print('PASS 121 panels of 253 gate pairs')
def main():
    assert __debug__ and sys.byteorder=='little'
    with TemporaryDirectory(dir=base) as tmp:
        t=Path(tmp)
        n=table(t/'prices.txt')
        generate(t)
        panels(t,n,1999900)
if __name__=='__main__':main()


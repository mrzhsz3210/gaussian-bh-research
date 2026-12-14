"""Exact proof for a bounded angular diameter, six tests at q=1/20."""
from pathlib import Path
from array import array
from fractions import Fraction as F
from math import comb
from itertools import combinations,combinations_with_replacement,product
from tempfile import TemporaryDirectory
from subprocess import run
from hashlib import sha256
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from join import norm,check
from tables import init,common,level
from verify import DIGEST
from wide.build import flags

def pointwise(prices,n):
    states=0
    for u in combinations_with_replacement(range(7),n):
        cost=sum(prices[t] for t in combinations(u,3))
        for alt in product(range(7),repeat=6-n):
            r=max([0]+[i for i,j in enumerate(sorted(u+alt),1) if j<i])
            t=sum(j<r for j in u)
            check(cost*max(1,r)>=24000*comb(n,3)*t)
            states+=1
    print('PASS n',n,'ordered truth states and labelled alternatives',states,flush=True)

def kernel():
    old=(here.parent/'triple.cpp').read_text(encoding='utf-8-sig')
    old=old.replace('0<=cutoff && cutoff<32','1<=cutoff && cutoff<=128')
    return old.replace('for(int a=cutoff;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)',
        'for(int a=0;a<cutoff;++a)for(int b=a;b<cutoff;++b)for(int c=b;c<cutoff;++c)').replace(
        'a+b+c<=63','a+b+c<=255').replace('int n=32;n<=4096','int n=128;n<=8192')

def test(work,row):
    cap,small,large,U,*v=row
    check(1<=cap<=128 and 3<=small<=large<=5 and len(v)==84 and v[-1]==0)
    prices=dict(zip(combinations_with_replacement(range(7),3),v))
    check(norm(prices)<10**7)
    print('max angle',F(cap,128),'norm',norm(prices),'target',U,flush=True)
    for n in range(small,large+1):pointwise(prices,n)
    path=work/'triple.txt'
    path.write_text(f'1 {cap}\n'+' '.join(map(str,v+[0]*33+[U]))+'\n')
    run([str(work/'triple.exe')],cwd=work,check=True)
    bound=F(U,120*24000)
    check(bound<F(4999,100000))
    check(bound+F(35,2)*F(2,10**6)<F(1,20))
    print('PASS central bound',bound,'uniform neighborhood',flush=True)

def compile_exe(work):
    run(flags+['-x','c++','-','-o',str(work/'triple.exe')],input=kernel().encode(),check=True)

if __name__=='__main__':
    with TemporaryDirectory(dir='.') as tmp:
        dest=Path(tmp).resolve()
        compile_exe(dest)
        init()
        with (dest/'inputs.bin').open('wb') as f:
            array('q',common()).tofile(f)
            level().tofile(f)
        check(sha256((dest/'inputs.bin').read_bytes()).hexdigest()==DIGEST)
        rows=[list(map(int,line.split())) for line in Path('prices.txt').read_text().splitlines()]
        check([row[:4] for row in rows]==[[52,3,3,143890],[32,4,4,143890],[23,5,5,143890]])
        for row in rows:test(dest,row)

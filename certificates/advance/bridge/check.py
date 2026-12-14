"""Exact finite and interval checks for the two intermediate angle ranges."""
import os,sys,subprocess
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement as comb,product
from pathlib import Path
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gate'))
from verify import certify

assert __debug__
def read(name):
    lines=Path(name+'.txt').read_text().splitlines()
    assert len(lines)==9 and lines[0]=='8'
    return [list(map(int,line.split())) for line in lines[1:]]
def price(row):
    assert len(row)==58 and row[55:57]==[0,0] and max(map(abs,row))<=300000
    p=dict(zip(comb(range(1,7),3),row))
    norm=0
    for a in product(range(1,7),repeat=3):
        norm+=abs(sum((-1)**sum(v)*p.get(tuple(sorted(i+j for i,j in zip(a,v))),0) for v in product((0,1),repeat=3)))
    assert norm<=10**7
    return p
def finite(k):
    end=0
    for i,(a,b,p,q) in enumerate(zip(*(read(s+str(k)) for s in ['first','second','left','right'])),1):
        assert p[:2]==q[:2] and end==p[0]<p[1]
        end=p[1]
        for row in (p,q):
            assert len(row)==11 and row[8:10]==[0,0]
            count,ub=certify(row)
            print('gate',k,i,count,ub,'target',1000*row[-1],flush=True)
        A,B=price(a),price(b)
        xys=(product(comb(range(1,7),3),comb(range(1,7),1)) if k=='D' else product(comb(range(1,7),2),repeat=2))
        for x,y in xys:
            for s in range(1,7):
                r=max([0]+[j for j,v in enumerate(sorted(x+y+(s,)),1) if j>=v])
                V=sum(v<=r for v in x+y)
                if k=='D':
                    z=3*A[x]+sum(B[tuple(sorted(u+y))] for u in combinations(x,2))
                    if s>2:z+=sum(p[v+1]for v in x)+3*q[y[0]+1]
                    assert z*max(1,r)>=3*48000*V
                else:
                    z=sum(A[tuple(sorted(x+(v,)))] for v in y)+sum(B[tuple(sorted(y+(v,)))] for v in x)
                    if s>2:z+=sum(p[v+1] for v in x)+sum(q[v+1] for v in y)
                    assert z*max(1,r)>=2*48000*V
        bound=Q(a[-1]+b[-1]+p[-1]+q[-1],4800000)
        assert bound<Q(501,10000)
        print('FDR upper',k,i,bound,flush=True)
    assert end==10**6
def angles():
    cpp=Path('../price/verify.cpp').read_text(encoding='utf8')
    for a,b in [
        ('ifstream f("../one/prices.txt")','ifstream f(path)'),
        ('ifstream f("inputs.bin",ios::binary)','ifstream f("../price/inputs.bin",ios::binary)'),
        ('for(int a=8;a<32;++a)','for(int a=lo;a<hi;++a)'),
        ('if(c<=a+b+1 && a+b+c<=63)','if(b>=u && c>=v && c<=a+b+1 && a+b+c<=63)'),
        ('void load(){','char path[80];int lo,hi,u,v; void load(){'),
        ('int main() {','int main() {cin>>path>>lo>>hi>>u>>v;assert(cin && 2<=lo && lo<hi && hi<=32);')]:
        assert cpp.count(a)==1
        cpp=cpp.replace(a,b)
    with TemporaryDirectory() as folder:
        exe=str(Path(folder)/'price.exe')
        subprocess.run(['g++','-O3','-ftrapv','-Wall','-Wextra','-std=c++17','-fopenmp','-x','c++','-','-o',exe],input=cpp.encode(),check=True)
        ranges={'A':['2 4 5 0','5 32 0 0'], 'B':['4 7 7 0','7 32 0 0'],
                'C':['4 7 0 0']*2, 'D':['7 32 0 0','4 7 0 7']}
        for k in keys:
            for name,args in zip(['first','second'],ranges[k]):
                args=f'{name}{k}.txt {args}'
                print(args,flush=True)
                subprocess.run([exe],input=args.encode(),check=True,env={**os.environ,'OMP_NUM_THREADS':'4'})
if __name__=='__main__':
    keys='ABCD'
    for k in keys:finite(k)
    angles()

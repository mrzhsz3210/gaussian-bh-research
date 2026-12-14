"""Verify price, gate and chamber bounds without using the optimizer."""
import itertools as it
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
import os,subprocess,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'gate'))
from verify import certify

def check(cond):
    if not cond:raise ArithmeticError('certificate rejected')
lo=int(sys.argv[1])
check(lo in (1,2))
def read(name):
    lines=Path(name+str(lo)+'.txt').read_text().splitlines()
    check(len(lines)==11 and lines[0]=='10')
    return [list(map(int,row.split())) for row in lines[1:]]
def verify_rows():
    start=0
    triples=list(it.combinations_with_replacement(range(1,7),3))
    for i,(a,b,p,q) in enumerate(zip(*map(read,['leaves','center','leafgate','centergate'])),1):
        check(p[:2]==q[:2] and start==p[0]<p[1])
        start=p[1]
        for s in [p,q]:
            check(len(s)==11 and s[8:10]==[0,0])
            n,ub=certify(s)
            print('gate',i,n,ub,1000*s[-1],flush=True)
        for row in [a,b]:
            check(len(row)==58 and row[55:57]==[0,0] and max(map(abs,row))<=300000)
            score=dict(zip(triples,row))
            mixed=0
            for x in it.product(range(1,7),repeat=3):
                mixed+=abs(sum((-1)**sum(j)*score.get(tuple(sorted(v+t for v,t in zip(x,j))),0) for j in it.product((0,1),repeat=3)))
            check(mixed<=10**7)
        alone,across=dict(zip(triples,a)),dict(zip(triples,b))
        for t in triples:
            for u,alt in it.product(range(1,7),repeat=2):
                xs=t+(u,)
                bs=sorted(xs+(alt,))
                r=max([0]+[j for j,v in enumerate(bs,1) if v<=j])
                V=sum(v<=r for v in xs)
                bound=3*alone[t]+sum(across[tuple(sorted(s+(u,)))] for s in it.combinations(t,2))
                if alt>2: bound+=sum(p[v+1] for v in t)+3*q[u+1]
                check(3*48000*V<=max(1,r)*bound)
        total=a[-1]+b[-1]+p[-1]+q[-1]
        print('FDR upper',i,Q(total,4800000),flush=True)
        check(total<240480)
    check(start==1000000)

def verify_triples():
    source=Path('../price/verify.cpp').read_text(encoding='utf8')
    for a,b in [
        ('ifstream f("../one/prices.txt")',f'ifstream f(mode==1?"leaves{lo}.txt":"center{lo}.txt")'),
        ('ifstream f("inputs.bin",ios::binary)','ifstream f("../price/inputs.bin",ios::binary)'),
        ('n<=2048','n<=8192'),
        ('for(int a=8;a<32;++a)',f'for(int a=(mode==1?5:{lo});a<(mode==1?32:5);++a)'),
        ('if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});',
         'if(c<=a+b+1 && a+b+c<=63 && (mode==1 || c>=5))candidates.push_back({a,b,c});'),
        ('int main() {','int main(){cin>>mode;assert(mode==1 || mode==2);'),
        ('void load(){','int mode; void load(){')]:
        check(source.count(a)==1)
        source=source.replace(a,b)
    with TemporaryDirectory(dir='.') as work:
        exe=str(Path(work).resolve()/'verify.exe')
        subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-fopenmp','-ftrapv','-x','c++','-','-o',exe],input=source.encode(),check=True)
        for mode in (1,2):
            print('mode',mode,flush=True)
            subprocess.run([exe],input=str(mode).encode(),check=True,env={**os.environ,'OMP_NUM_THREADS':'4'})
if __name__=='__main__':
    verify_rows()
    verify_triples()





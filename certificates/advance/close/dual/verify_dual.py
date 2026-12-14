"""Integer pointwise checks, certified bivariate gates and marked trivariate scores."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as comb,product
from pathlib import Path
from tempfile import TemporaryDirectory
import os,sys,subprocess
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'gate'))
from verify import certify

def check(test):
    if not test:raise ArithmeticError('certificate rejected')

def read(name):
    lines=Path(name+'.txt').read_text().splitlines()
    check(len(lines)==9 and lines[0]=='8')
    return [list(map(int,line.split())) for line in lines[1:]]

def score(row):
    pairs=list(comb(range(1,7),2))
    tags=[a+(b,) for a in pairs for b in range(1,7)]
    check(len(row)==128 and row[-3:-1]==[0,0] and max(map(abs,row))<=300000)
    values=dict(zip(tags,row))
    def value(i,j,k):return values.get((min(i,j),max(i,j),k),0)
    norm=sum(abs(sum((-1)**(u+v+w)*value(i+u,j+v,k+w)for u,v,w in product((0,1),repeat=3)))for i,j,k in product(range(1,7),repeat=3))
    check(norm<=10**7)
    return value

def gates():
    prices=read('prices')
    tables=read('gates')
    for i,row in enumerate(tables):
        check(len(row)==11 and row[8:10]==[0,0])
        n,top=certify(row)
        print('gate',i+1,n,top,1000*row[-1],flush=True)
    for i,(m,n) in enumerate([(0,0),(1,1),(2,2),(3,3),(4,5),(6,7)]):
        a,b=prices[m],prices[n]
        p,q=tables[m],tables[n]
        check(p[:2]==q[:2]==([0,30000] if i%2==0 else [30000,1000000]))
        A,B=score(a),score(b)
        den=4 if m==n else 2
        for x,y in product(comb(range(1,7),2),repeat=2):
            for alt in range(1,7):
                z=sorted(x+y+(alt,))
                r=max([0]+[k for k,t in enumerate(z,1) if t<=k])
                v=sum(t<=r for t in x+y)
                total=sum(A(*x,t)for t in y)+sum(B(*y,t)for t in x)
                if alt>3:total+=sum(p[t+1]for t in x)+sum(q[t+1]for t in y)
                check(den*24000*v<=max(1,r)*total)
        upper=Q(2*(a[-1]+b[-1]+p[-1]+q[-1]),den*2400000)
        print('FDR upper',i+1,upper,flush=True)
        check(upper<Q(1,20))

def trios():
    source=Path('../../price/verify.cpp').read_text(encoding='utf8')
    for a,b in [
        ('ifstream f("../one/prices.txt")','ifstream f("rows.txt")'),
        ('ifstream f("inputs.bin",ios::binary)','ifstream f("../../../price/inputs.bin",ios::binary)'),
        ('for(int a=8;a<32;++a)','for(int a=0;a<high;++a)'),
        ('if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});',
         'if(c>=5 && c<=a+b+1 && a+b+c<=63 && low<=(mode==1?a:b) && (mode==1?a:b)<high)candidates.push_back({a,b,c});'),
        ('int main() {','int main(){cin>>mode>>low>>high;assert(0<=low && low<high && high<=5);'),
        ('int score(int which','int mode,low,high; int score(int which'),
        ('if(i>j)swap(i,j);'+chr(10)+'    if(j>k)swap(j,k);','if(mode==2){swap(i,j);swap(j,k);}'),
        ('for(int k=j;k<=6;++k){','for(int k=1;k<=6;++k){')]:
        check(source.count(a)==1)
        source=source.replace(a,b)
    with TemporaryDirectory(dir='.') as work:
        dst=Path(work).resolve()
        exe=str(dst/'verify.exe')
        subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-fopenmp','-ftrapv','-x','c++','-','-o',exe],input=source.encode(),check=True)
        prices=read('prices')
        for low,high,keys in [(0,2,[0,1,4,6]),(2,5,[2,3,5,7])]:
            rows=[prices[i]for i in keys]
            (dst/'rows.txt').write_text('4\n'+''.join(' '.join(map(str,row))+'\n'for row in rows),encoding='utf8')
            for mode in ([1] if high==2 else [2,1]):
                print('range',low,high,'mode',mode,'rows',[i+1 for i in keys],flush=True)
                subprocess.run([exe],input=f'{mode} {low} {high}'.encode(),cwd=dst,check=True,env={**os.environ,'OMP_NUM_THREADS':'4'})
if __name__=='__main__':
    gates()
    trios()




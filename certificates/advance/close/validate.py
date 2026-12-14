"""Reuse ../price's integer verifier with only the input and initial boxes changed."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,combinations_with_replacement as comb,product
from pathlib import Path
import os,subprocess,tempfile

def require(x):
    if not x:raise ArithmeticError('certificate check failed')

def check_rows():
    path=Path('prices.txt')
    lines=path.read_text().splitlines()
    require(lines[0]=='3' and len(lines)==4)
    triples=list(comb(range(1,7),3))
    rows=[list(map(int,s.split())) for s in lines[1:]]
    score=[]
    for row in rows:
        require(len(row)==58 and row[55:57]==[0,0] and max(map(abs,row))<=300000)
        q=dict(zip(triples,row))
        mixed=0
        for a in product(range(1,7),repeat=3):
            mixed+=abs(sum((-1)**sum(j)*q.get(tuple(sorted(v+t for v,t in zip(a,j))),0) for j in product((0,1),repeat=3)))
        require(mixed<=10**7)
        print('third difference norm',mixed,flush=True)
        score.append(q)
    for t in triples:
        for u in range(1,7):
            truth=t+(u,)
            triple=[tuple(sorted(x)) for x in combinations(truth,3)]
            solo=sum(score[0][x] for x in triple)
            group=3*score[1][t]+sum(score[2][x] for x in triple[1:])
            for alt in range(1,7):
                a=sorted(truth+(alt,))
                r=max([0]+[i for i,x in enumerate(a,1) if x<=i])
                v=sum(x<=r for x in truth)
                require(4*6000*v<=max(r,1)*solo and 3*6000*v<=max(r,1)*group)
    for total in [rows[0][-1],rows[1][-1]+rows[2][-1]]:
        require(total<30000)
        print('upper',Q(total,600000),flush=True)
    print('input SHA256',sha256(path.read_bytes()).hexdigest(),flush=True)
    return lines[1:]

def main():
    rows=check_rows()
    core=Path('../price/verify.cpp').read_text(encoding='utf8')
    sub=[
      ('ifstream f("../one/prices.txt")','ifstream f("single.txt")'),
      ('ifstream f("inputs.bin",ios::binary)','ifstream f("../../price/inputs.bin",ios::binary)'),
      ('for(int a=8;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)',
       'for(int a=0;a<8;++a)for(int b=a;b<8;++b)for(int c=b;c<8;++c)'),
      ('if(c<=a+b+1 && a+b+c<=63)candidates.push_back({a,b,c});',
       'if(c<=a+b+1 && (mode==1?c>=4:mode==2?c<4:a<4))candidates.push_back({a,b,c});'),
      ('int main() {','int mode; int main(){cin>>mode;assert(mode>=1 && mode<=3);'),
      ('bool verify(const Data &d) {','extern int mode; bool verify(const Data &d) {')]
    for a,b in sub:
        require(core.count(a)==1)
        core=core.replace(a,b)
    with tempfile.TemporaryDirectory(dir='.') as work:
        dst=Path(work).resolve()
        subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-fopenmp','-ftrapv','-x','c++','-','-o','verify.exe'],input=core.encode(),cwd=dst,check=True)
        for mode,row in enumerate(rows,1):
            print('mode',mode,flush=True)
            (dst/'single.txt').write_text('1\n'+row+'\n',encoding='utf8')
            subprocess.run([str(dst/'verify.exe')],cwd=dst,input=str(mode).encode(),check=True,env={**os.environ,'OMP_NUM_THREADS':'4'})
if __name__=='__main__':main()



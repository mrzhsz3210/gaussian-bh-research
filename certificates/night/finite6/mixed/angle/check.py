"""Exact pointwise and angular tests. Run in this directory with assertions enabled."""
from pathlib import Path
from array import array
from itertools import product,combinations_with_replacement,permutations
from tempfile import TemporaryDirectory
from hashlib import sha256
from subprocess import run
import sys
from cases import edges,triangles,model
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root))
sys.path.insert(0,str(root/'wide'))
from join import Q,norm,check
from refine import source,flags,tables

def graph():
    hist=[0]*4
    for bits in product(range(2),repeat=10):
        near={e for e,k in zip(edges,bits) if k}
        case=min(len(near),3)
        if case==2 and len(set().union(*near))<4:case=3
        low,_,_=model(case)
        def fits(p):
            for (i,j),(a,b) in low.items():
                chosen=tuple(sorted((p[i],p[j]))) in near
                if a==2 and chosen or b==2 and not chosen:return False
            return True
        check(any(fits(p) for p in permutations(range(5))))
        if case==3:
            check(low[2,3][1]+low[3,4][1]<=low[2,4][1])
        hist[case]+=1
    check(hist==[1,10,15,998])
    print('PASS graph counts',hist,flush=True)

def pointwise(case,rows):
    limits,groups,boxes=model(case)
    check(len(rows)==len(groups) and sorted(sum(groups,[]))==triangles)
    check(all(len(r)==118 and r[83]==0 and max(map(abs,r))<=220000 for r in rows))
    factors=[60//len(g) for g in groups]
    check(all(len(g)*m==60 for g,m in zip(groups,factors)))
    for e,(lo,hi) in limits.items():
        mult=[m*sum(set(e).issubset(t) for t in g) for m,g in zip(factors,groups)]
        for i in range(lo,hi+1):
            check(sum(w*r[84+i] for w,r in zip(mult,rows))==0)
    for g,(a,b) in zip(groups,boxes):
        for t in g:
            h=[e for e in edges if set(e).issubset(t)]
            check(len(h)==3)
            for j in range(3):
                check(0<=a[j]<=sorted(limits[e][0] for e in h)[j])
                check(sorted(limits[e][1] for e in h)[j]<=b[j]<=10)
        check(any(x<y<z<x+y and 4*a[0]<x<4*b[0] and 4*a[1]<y<4*b[1] and 4*a[2]<z<4*b[2]
                  for x,y,z in product(range(1,40),repeat=3)))
    if case==3:
        # The preceding small-diameter certificate covers all angles <= 23/128.
        for t in groups[2]:
            dist=[[0 if i==j else limits[tuple(sorted((i,j)))][1] for j in range(5)] for i in range(5)]
            for i in t:
                for j in t:dist[i][j]=min(1,dist[i][j])
            for k in range(5):
                for i,j in product(range(5),repeat=2):
                    dist[i][j]=min(dist[i][j],dist[i][k]+dist[k][j])
            check(4*max(map(max,dist))<=23)
        boxes[2][0][2]=1
    prices=[dict(zip(combinations_with_replacement(range(7),3),r[:84])) for r in rows]
    size=max(map(norm,prices))
    check(size<10**7)
    terms=[(t,m,p) for g,m,p in zip(groups,factors,prices) for t in g]
    count=0
    for v in product(range(7),repeat=5):
        amount=sum(m*p[tuple(sorted(v[i] for i in t))] for t,m,p in terms)
        for alt in range(7):
            r=max([0]+[j for j,w in enumerate(sorted(v+(alt,)),1) if w<j])
            true=sum(w<r for w in v)
            check(max(r,1)*amount>=60*24000*true)
            count+=1
    check(count==7**6 and sum(r[-1] for r in rows)==143890)
    print('PASS case',case,'states',count,'max norm',size,'target sum',143890,flush=True)
    return boxes

def kernel():
    old=source()
    block='for(int a=cutoff;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)'
    replacement='''int l[3],r[3];
    for(int& v:l){cin>>v;assert(cin);}
    for(int& v:r){cin>>v;assert(cin);}
    for(int i=0;i<3;++i)assert(0<=l[i]&&l[i]<r[i]&&r[i]<=10);
    for(int a=l[0];a<r[0];++a)for(int b=max(a,l[1]);b<r[1];++b)for(int c=max(b,l[2]);c<r[2];++c)'''
    check(old.count(block)==1)
    return old.replace(block,replacement)

def prepare(work):
    run(flags+['-x','c++','-','-o',str(work/'triple.exe')],input=kernel().encode(),check=True)
    tables.A=32768
    tables.init()
    path=work/'inputs.bin'
    with path.open('wb') as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    digest=sha256(path.read_bytes()).hexdigest()
    print('input',digest,flush=True)
    check(digest=='bf5081f5e2d706c291a096a045e64cf5fdef5d7d8f4f82e9209f239929735ad9')

def verify(work,pricefile):
    graph()
    rows=[list(map(int,line.split())) for line in pricefile.read_text().splitlines()]
    offset=0
    for case in range(5):
        part=rows[offset:offset+len(model(case)[1])]
        boxes=pointwise(case,part)
        for row,(a,b) in zip(part,boxes):
            offset+=1
            print('row',offset,'box',a,b,'target',row[-1],flush=True)
            (work/'triple.txt').write_text('1 0\n'+' '.join(map(str,row))+'\n')
            run([str(work/'triple.exe')],cwd=work,input=' '.join(map(str,a+b)).encode(),check=True)
    check(offset==len(rows)==12)
    bound=Q(143890,120*24000)
    check(bound<Q(4999,100000) and bound+Q(35,2)*Q(2,10**6)<Q(1,20))
    print('PASS all rows',offset,'central FDR <',bound,'uniform neighborhood',flush=True)

if __name__=='__main__':
    with TemporaryDirectory(dir='.') as tmp:
        work=Path(tmp).resolve()
        prepare(work)
        verify(work,Path('prices.txt'))

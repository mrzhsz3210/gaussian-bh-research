"""Exact BH state checks and rigorous continuous trivariate verification."""
from subprocess import run
from tempfile import TemporaryDirectory
import sys
from multi import Path,read,verify,permutations,basis,np,SCALE,edges,F,lower
from bank import E,make,P

here=Path(__file__).resolve().parent
def source(K,A):
    old=(here.parent/'gate.cpp').read_text(encoding='utf-8-sig')
    tight=(here.parent/'wide'/'tight.hpp').read_text(encoding='utf-8-sig')
    return old[:old.index('constexpr int A=')]+f'''
constexpr int A={A},L=65536,D={2*K},H=D*(D+1)/2;
constexpr I P=1LL<<30,Q=1LL<<27,E={E};
struct Interval{{I lo,hi;}};
'''+old[old.index('I sine[A'):old.index('constexpr I E2=')]+old[old.index('Interval operator+'):old.index('Interval power(')]+tight+'\n'+(here/'high.cpp').read_text(encoding='utf-8-sig')

def compile_at(dest,K,A):
    assert A in (4096,8192,16384,32768)
    exe=dest/f'check{K}_{A}.exe'
    if not exe.exists():
        run(['g++','-O3','-std=c++17','-fopenmp','-Wall','-Wextra','-fsanitize=signed-integer-overflow',
             '-fsanitize-undefined-trap-on-error','-x','c++','-','-o',str(exe)],
             input=source(K,A).encode(),check=True)
    return exe

def encode(K,p,l,r):
    cut=edges(K,r)
    label=[cut.index(x)-1 for x in cut]
    C=np.zeros((2*K+1,)*3,dtype=np.int64)
    for coeff,key in zip(p,basis(K)):
        for i,j,k in permutations(key):
            C[label[i],label[j],label[k]]+=coeff
    assert sum(map(abs,C.ravel()))<=1200*SCALE
    goal=(6*P*SCALE*lower(K,l))//1
    return C.tobytes()+np.array([goal],dtype=np.int64).tobytes()

def enter(dest,path,K,group=None,A=4096):
    l,r,p=verify(K,path,group)
    exe=compile_at(dest,K,A)
    binary=dest/'inputs.bin'
    make(binary,r,K,A)
    with binary.open('ab') as f:f.write(encode(K,p,l,r))
    print('checking K',K,'level',l,r,'A',A,flush=True)
    from subprocess import Popen,PIPE
    last=None
    with Popen([str(exe)],cwd=dest,stdout=PIPE,text=True) as job:
        for line in job.stdout:
            print(line.strip(),flush=True)
            last=line.split()
        if job.wait():raise ArithmeticError('rejected angular bound')
    assert last[:2]==['PASS','boxes'] and int(last[4])<int(last[6])==(6*P*SCALE*lower(K,l))//1
    return int(last[2])

def replay(K):
    with TemporaryDirectory(dir='.') as root:
        dest=Path(root).resolve()
        covered=[]
        initial=None
        total=segments=0
        for directory in sorted((here/'prices'/str(K)).iterdir()):
            group=tuple(map(int,directory.name))
            covered.extend(group)
            paths=sorted(directory.glob('*.txt'))
            last=read(K,paths[0])[0]
            if initial is None:initial=last
            assert last==initial
            print('truth counts',*group,flush=True)
            for path in paths:
                l,r,p=read(K,path)
                assert last==l
                dense=(K==5 and F(617,1000)<=l<F(625,1000)) or (K==6 and 5 in group and l<F(632,1000)) or (K==7 and l<F(682,1000))
                angles=8192 if dense else 4096
                total+=enter(dest,path,K,group,A=angles)
                segments+=1
                last=r
            assert last==F(K,K+K//2)
        assert sorted(covered)==list(range(3,K))
        print('PASS K',K,'from',initial,'to',last,'segments',segments,'boxes',total)

if __name__=='__main__':
    replay(int(sys.argv[1]))



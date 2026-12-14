"""Replay the continuous inequalities in an empty temporary directory."""
from array import array
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys
from verify_pair import root,verify,check
sys.path.insert(0,str(root/'wide'))
from verify import DIGEST,grid
from gate_tables import init,tables,tablefile,threshold
from nodes import budget
from refine import flags,source
from local import localized

def generate(name):
    if name=='truth':
        code=source()
        old='for(int a=cutoff;a<32;++a)for(int b=a;b<32;++b)for(int c=b;c<32;++c)'
        new='''int edge;cin>>edge;assert(cin&&0<=edge&&edge<=cutoff);
    for(int a=edge?0:cutoff;a<(edge?edge:32);++a)for(int b=max(a,cutoff);b<32;++b)for(int c=b;c<32;++c)'''
        check(code.count(old)==1)
        return code.replace(old,new)
    code=localized()
    for old,new in [('n==4096','n==8192'),('n<=4096','n<=8192'),
                    ('int cutoff,number;','int cutoff,number,top;'),
                    ('int k=cutoff;k<32;k++','int k=cutoff;k<top;k++'),
                    ('prices>>number>>cutoff;','prices>>number>>cutoff>>top;assert(cutoff<top&&top<=32);')]:
        check(code.count(old)==1)
        code=code.replace(old,new)
    return code

def prepare(work,name):
    exe=work/(name+'.exe')
    run(flags+['-x','c++','-','-o',str(exe)],input=generate(name).encode(),check=True)
    path=work/'inputs.bin'
    if name=='truth':tables.A=32768
    init()
    with path.open('wb') as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    digest=sha256(path.read_bytes()).hexdigest()
    expected='bf5081f5e2d706c291a096a045e64cf5fdef5d7d8f4f82e9209f239929735ad9' if name=='truth' else DIGEST
    check(digest==expected)
    print(name,'digest',digest,flush=True)
    return exe

def truth(work,exe,rows):
    for j,row in enumerate(rows,1):
        (work/'triple.txt').write_text('1 14\n'+' '.join(map(str,row))+'\n')
        edge=5 if j%3==0 else 0
        print('truth row',j,'short limit',edge,'target',row[-1],flush=True)
        run([str(exe)],cwd=work,input=str(edge).encode(),check=True)
    print('PASS truth rows',len(rows),flush=True)

def schedule(rows):
    nodes={}
    old=set(k for t in grid() for k in t)
    for j,row in enumerate(rows,1):
        a,b=row[:2]
        grid0=set(k for k in old if a<=k<=b)
        if j==11:grid0.update([112500,113500])
        if j>=13:grid0.update([60,120,300])
        seq=sorted(grid0)
        check(seq[0]==max(10,a) and seq[-1]==b)
        for x,y,z in zip(seq[:1]+seq,seq,seq[1:]+seq[-1:]):
            nodes.setdefault(y,[]).append((j,x,z))
    return nodes

def gate(work,exe,rows):
    plans=schedule(rows)
    count=boxes=0
    for k in sorted(plans):
        path=work/f'g{k}.bin'
        with path.open('wb') as f:tablefile(k).tofile(f)
        for j,a,b in plans[k]:
            row=rows[j-1]
            header='1 14 32' if j%3 else '1 0 5'
            (work/'gate.txt').write_text(header+'\n'+' '.join(map(str,row))+'\n')
            args=f'1 {k} {a} {threshold(a)} {b} {threshold(b)} {budget(k)}'
            result=run([str(exe)],input=args,text=True,cwd=work,capture_output=True)
            print('gate row',j,result.stdout.strip(),flush=True)
            result.check_returncode()
            fields=result.stdout.split()
            check(fields[:5]==['PASS','1',str(k),str(a),str(b)])
            check(int(fields[10])<int(fields[12])==row[-1]*tables.P)
            count+=1;boxes+=int(fields[8])
        path.unlink()
    print('PASS gate rows',len(rows),'distinct nodes',len(plans),'visits',count,'boxes',boxes,flush=True)

if __name__=='__main__':
    check(sys.argv[1:] in (['truth'],['gate']))
    name=sys.argv[1]
    ts,gs=verify()
    with TemporaryDirectory(dir='.') as folder:
        work=Path(folder).resolve()
        exe=prepare(work,name)
        if name=='truth':truth(work,exe,ts)
        else:gate(work,exe,gs)

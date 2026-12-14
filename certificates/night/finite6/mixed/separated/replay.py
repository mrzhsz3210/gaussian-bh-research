"""Compile the two integer kernels and replay the angular inequalities for selected partitions."""
from array import array
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys
from verify_cluster import root,check,geometry,read,plans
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
        new='''int kind;cin>>kind;assert(cin&&0<=kind&&kind<=2);
    for(int a=kind?0:cutoff;a<(kind?5:32);++a)
        for(int b=kind==2?a:max(a,cutoff);b<(kind==2?5:32);++b)
        for(int c=b;c<(kind==2?5:32);++c)'''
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

def truth(work,exe,cases):
    for case in cases:
        t=geometry(case)[0]
        rows=read(case)[0]
        for j,row in enumerate(rows):
            (work/'triple.txt').write_text('1 14\n'+' '.join(map(str,row))+'\n')
            kind=t[j%len(t)]
            print('truth',case,j+1,'kind',kind,'target',row[-1],flush=True)
            run([str(exe)],cwd=work,input=str(kind).encode(),check=True)
        print('PASS truth',case,'rows',len(rows),flush=True)

def schedule(cases):
    nodes={}
    base={k for t in grid() for k in t}|{60,120,300,112500,113500}
    for case in cases:
        g=geometry(case)[1]
        for j,row in enumerate(read(case)[1],1):
            a,b=row[:2]
            grid0={k for k in base if a<=k<=b}
            if case=='D' and j==7:grid0.update([5900,6100])
            if case=="D" and j==15:grid0.update([2900,2950,3050,3100,3300])
            if case=="M" and j in (9,12,15,18,21,24,27):
                extra=[1200,1300,1400,1500,1600,1900,1975,2025,2150,2200,2300,
                       2900,2950,3050,3100,3300,3700,3900,3950,4050,4100,4300,
                       113250,113750,113875]
                grid0.update(k for k in extra if a<k<b)
            if case=="Q" and j in (5,7,8,13,14):
                extra=[2900,2950,3050,3100,3300,3500,3700,3900,3950,4050,4100,
                       5200,5300,5500,5600,5800,5900,6100,113250,113750,113875]
                grid0.update(k for k in extra if a<k<b)
            if case=="M" and j in (23,25):
                grid0.update([1900,1975,2025,2050,2150,2200])
            if case=="M" and j==23:
                grid0.update([5500,5600,5800,5900,5950])
            if case=="M" and j==18:
                grid0.update([113812,113938,113969,113985,113993])
            if case=="Q" and j==9:
                grid0.update([4900,4950,5000,5050,5150,5200,5300])
            if case=="Q" and j==12:
                grid0.update([5800,5900,5950])
            first=max(10,a)
            if case=="M" and j in (24,26):
                grid0.remove(10)
                grid0.update([9,30])
                first=9
            seq=sorted(grid0)
            check(seq[0]==first and seq[-1]==b)
            for x,y,z in zip(seq[:1]+seq,seq,seq[1:]+seq[-1:]):
                nodes.setdefault(y,[]).append((case,j,row,g[(j-1)%len(g)],x,z))
    return nodes

def gate(work,exe,cases):
    nodes=schedule(cases)
    count=boxes=0
    for k in sorted(nodes):
        path=work/f'g{k}.bin'
        with path.open('wb') as f:tablefile(k).tofile(f)
        for case,j,row,short,a,b in nodes[k]:
            header='1 0 5' if short else '1 14 32'
            (work/'gate.txt').write_text(header+'\n'+' '.join(map(str,row))+'\n')
            args=f'1 {k} {a} {threshold(a)} {b} {threshold(b)} {budget(k)}'
            result=run([str(exe)],input=args,text=True,cwd=work,capture_output=True)
            print('gate',case,j,result.stdout.strip(),flush=True)
            result.check_returncode()
            fields=result.stdout.split()
            check(fields[:5]==['PASS','1',str(k),str(a),str(b)])
            check(int(fields[10])<int(fields[12])==row[-1]*tables.P)
            count+=1;boxes+=int(fields[8])
        path.unlink()
    print('PASS gate',''.join(cases),'distinct nodes',len(nodes),'visits',count,'boxes',boxes,flush=True)

if __name__=='__main__':
    name=sys.argv[1]
    cases=sys.argv[2] if len(sys.argv)>2 else ''.join(plans)
    check(name in ('truth','gate') and set(cases)<=set(plans) and len(set(cases))==len(cases)>0)
    with TemporaryDirectory(dir='.') as folder:
        work=Path(folder).resolve()
        exe=prepare(work,name)
        if name=='truth':truth(work,exe,cases)
        else:gate(work,exe,cases)

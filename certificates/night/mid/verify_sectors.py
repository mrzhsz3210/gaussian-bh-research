"""Rebuild and audit trivariate angle bounds independently of the price search."""
import hashlib, json, sys, subprocess, tempfile, os
from pathlib import Path
from collections import defaultdict
from contextlib import redirect_stdout
import tables
from proof import chains, discrete, domain, interval, require, P, DEN, UNIT
from interp import floor5, charges

ROOT=Path(__file__).resolve().parent
CERT=ROOT/'cert'
EVIDENCE=ROOT/'verified'
BINARY=ROOT/('turbo.exe' if os.name=='nt' else 'turbo')

def digest(x):return hashlib.sha256(x).hexdigest()
def all_ints(x):
    if type(x)==int:return True
    if isinstance(x,list):return all(all_ints(v)for v in x)
    return False

def check_row(data,row,levels):
    require(all(all_ints(row[k])for k in ['edges','coeff','goals']),'integers')
    n=discrete(data,row)
    f=sum(charges(data,row))
    require(len(row['goals'])==2,'endpoints')
    margins=[]
    for q,b,g in zip(data['q'],levels,row['goals']):
        require(len(g)==len(row['coeff']) and all(abs(x)<=1000000 for x in g),'goals')
        margin=b-(sum(g)+f*5*UNIT/q)/data['S']
        margins.append(int((margin*10**9).lower().floor().unique_fmpz()))
    return n,min(margins)

def load_bands(first,last):
    idx=defaultdict(list)
    start=first
    total=0;profiles=0;gmin=10**10;absolute=10**12
    files=[]
    for path in CERT.glob('band*.json'):
        l,r=map(int,path.stem[4:].split('_'))
        if first<=l and r<=last:files.append((l,r,path))
    for l,r,path in sorted(files):
        raw=path.read_bytes()
        data=json.loads(raw)
        require(l==start<r and data['q']==[l,r],'continuity')
        require(all(all_ints(data[k])for k in ['q','knots','cut','S','rho']),'data')
        chains(data)
        require(data['S']==24000,'integer price scale')
        levels=floor5(data)
        a=[check_row(data,row,levels)for row in data['rows']]
        n=sum(v for v,_ in a)
        g=min(w for _,w in a)
        require(g>0,(path,g))
        print('BAND',l,r,'rows',len(a),'states',n,'gap_e9',g,'sha256',digest(raw),flush=True)
        for h,q in enumerate((l,r)):idx[q].append((data,h))
        start=r;total+=n;profiles+=len(a);gmin=min(gmin,g)
        absolute=min(absolute,g*l//5000)
    require(start==last and first<last,'end')
    print('DISCRETE PASS',first,last,len(files),'rows',profiles,'states',total,'gap_e9',gmin,'gap_e12_absolute',absolute,flush=True)
    return idx

def jobs(q,bundle):
    pools=defaultdict(dict)
    asked=0
    truth=tuple(2*i*q for i in range(1,6))
    for data,h in bundle:
        k=data['knots'][h]
        for row in data['rows']:
            gate=tuple(k[j]for j in interval(row,k)[1:-1])
            dom=domain(row['mode'],data['cut'])
            for j,(d,c,g) in enumerate(zip(dom,row['coeff'],row['goals'][h])):
                knots=truth if j<len(dom)//2 else gate
                require(len(c)==21*(len(knots)+1) and 1<=len(knots)<=5,'cuts')
                v=pools[d,knots]
                key=tuple(c)
                v[key]=min(g,v.get(key,g))
                asked+=1
    thresholds=sorted({x for _,knots in pools for x in knots})
    tasks=[]
    for (d,k),v in sorted(pools.items()):
        rows=sorted(v.items())
        for offset in range(0,len(v),48):
            piece=rows[offset:offset+48]
            tar=[g*P*q//(5*UNIT)for _,g in piece]
            body=[[*d,len(k),len(piece)],k]+[[*c,t]for (c,_),t in zip(piece,tar)]
            raw='\n'.join(' '.join(map(str,row))for row in body)+'\n'
            tasks.append((raw,tar,1 if d[0]==d[2] and d[0]>0 else 3))
    return thresholds,tasks,asked

def signature(q,cuts,tasks):
    return digest((str((q,cuts))+'\n'+''.join(t[0] for t in tasks)).encode('ascii'))

def recompute(q,cuts,tasks,path):
    with path.open('w',encoding='ascii',newline='\n') as f:
        print('INPUT',q,signature(q,cuts,tasks),file=f)
        with redirect_stdout(f):tables.level(q,cuts)
        for raw,tar,nrot in tasks:
            print('TASK',digest(raw.encode('ascii')),file=f)
            z=subprocess.run([str(BINARY)],input=raw,text=True,capture_output=True)
            print(z.stdout,end='',file=f,flush=True)
            if z.returncode or z.stderr:
                raise RuntimeError((q,digest(raw.encode('ascii')),z.stderr))
        print('END',q,file=f)

def audit(q,cuts,tasks,path):
    lines=iter(path.read_text(encoding='ascii').splitlines())
    require(next(lines)==f'INPUT {q} {signature(q,cuts,tasks)}','input digest')
    p=next(lines).split()
    require(p[:5]==['PASS','level',str(q),'thresholds',str(len(cuts))] and int(p[7])<2**20,'table')
    boxes=0;slack=10**30
    for raw,tar,nrot in tasks:
        require(next(lines)=='TASK '+digest(raw.encode('ascii')),'task digest')
        for rotation in range(nrot):
            require(next(lines)==f'rotation {rotation}','rotation')
            n=32;count=0;children=None
            for line in lines:
                if line.startswith('pending '):continue
                parts=line.split()
                require(parts[0]=='n' and parts[2]=='boxes' and parts[4]=='children','sizes')
                width,b,c=map(int,parts[1::2])
                require(n==width<=4096 and b>0 and c>=0 and (children is None or children==b),'tree')
                children=c;count+=b;n*=2
                if not c:break
            require(children==0,'unfinished')
            for i,goal in enumerate(tar):
                z=next(lines).split()
                require(z[:3]==['OK',str(i),'upper'] and z[4:]==['target',str(goal)],'goal')
                val=int(z[3]);require(-10**18<val<goal,'margin')
                slack=min(slack,goal-val)
            require(next(lines)==f'PASS {len(tar)} rows boxes {count}','count')
            boxes+=count
    require(next(lines)==f'END {q}' and next(lines,None) is None,'complete')
    return boxes,slack

def main(first,last,run):
    require(__debug__,'Python assertions')
    for source in ['verify_sectors.py','proof.py','interp.py','tables.py','turbo.cpp']:
        print('SOURCE',source,digest((ROOT/source).read_bytes()))
    idx=load_bands(first,last)
    if run:tables.common()
    total=0;need=0;actual=0;slack=10**30
    for q,bundle in sorted(idx.items()):
        cuts,tasks,asked=jobs(q,bundle)
        path=(Path.cwd() if run else EVIDENCE)/(str(q)+'.log')
        if run:recompute(q,cuts,tasks,path)
        boxes,s=audit(q,cuts,tasks,path)
        n=sum(len(t) for _,t,_ in tasks)
        print('LEVEL',q,'requested',asked,'unique',n,'boxes',boxes,'slack',s,'sha256',digest(path.read_bytes()),flush=True)
        total+=boxes;need+=asked;actual+=n;slack=min(slack,s)
    print('PASS',first,last,'levels',len(idx),'requested',need,'unique',actual,'boxes',total,'slack',slack,flush=True)

if __name__=='__main__':
    require(len(sys.argv) in (2,4) and sys.argv[1] in ('run','audit'),'run|audit [first last]')
    require(len(sys.argv)==2 or sys.argv[1]=='run','audit checks all delivered levels')
    first,last=map(int,sys.argv[2:]) if len(sys.argv)==4 else (50000,614000)
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        os.chdir(tmp)
        try:main(first,last,sys.argv[1]=='run')
        finally:os.chdir(ROOT)






"""Prices are invariant under inner permutations. Geometry keeps all six labelled distances."""
from xcheck import base,sys,subprocess,json,Path,TemporaryDirectory,ThreadPoolExecutor,common,generate
from triprice import check,np,mult,g,Q
from pricing import knots
cells=[(4,4,6,4,6,6),(4,4,6,5,5,5),(4,4,6,5,5,6)]
cuts=[0,6,12,20,30,44,55,70,90]
def cap(p,row,cell):
    v=check(p,row)
    def fee(j,d):
        c={u:Q(v[j+k],mult)for k,u in enumerate(knots)}
        assert all(x<=0 or u==1 for u,x in c.items())
        return int((mult*g(c,Q(d,20))).upper().ceil().unique_fmpz())
    return 3*v[0]+v[1]+sum(max(fee(14 if j in (2,4,5) else 2,d)for d in cuts[i:i+2])for j,i in enumerate(cell))
def table(folder):
    a=json.loads((base/'bridge3.json').read_text(encoding='ascii'))
    plans=a['plans']
    assert len(plans)==36 and all(type(x)is int and 0<=x<=16 for p in plans for x in p)
    assert all(len(p)==3 for p in plans)
    assert [tuple(row[:6])for row in a['rows']]==cells
    with (folder/'costs.txt').open('w',encoding='ascii')as f:
        print(len(plans),file=f)
        for p in plans:print(*p,file=f)
        for s,row in zip(cells,a['rows'],strict=True):
            costs=[cap(p,v,s)for p,v in zip(plans,row[-1],strict=True)]
            print(*[k for j in s for k in cuts[j:j+2]],*costs,file=f)
    print('PASS 3 boxes, 36 prices per box, 14301 marked vertices each',flush=True)
def make(folder):
    table(folder)
    common(folder)
    generate(folder)
    subprocess.run([sys.executable,'-B','-c','from radial import fine,classes,prep,augment,Path;'
               'from tables import cuts;import sys;fine[:]=cuts;p=Path(sys.argv[1]);prep(p,classes);augment(p)',
               folder/'project.bin'],cwd=base.parent/'six',check=True)
    print('PASS rebuilt all projection and charge tables',flush=True)
def geometry(folder):
    exe=folder/'bridge3.exe'
    subprocess.run(['g++','-O3','-std=c++17',base/'bridge3.cpp','-o',exe],check=True)
    threshold=1999900
    def run(i):
        j=min(240,i+6)
        p=subprocess.run([exe,folder/'costs.txt',str(i),str(j),'2',str(threshold),folder/'rates.bin'],cwd=folder,
                capture_output=True,text=True,check=True)
        vals=[s.split()for s in p.stdout.splitlines()if s.startswith('MAX ')]
        info=[s.split()for s in p.stderr.splitlines()if s.startswith('T ')]
        assert [int(row[1])for row in vals]==list(range(len(cells)))
        assert [int(row[1])for row in info]==list(range(i,j+1,2))
        assert all(int(row[3])==len(cells)*561 for row in info)
        m=max(int(row[2])for row in vals)
        if m>threshold:print('FAILED',p.stdout[:600],flush=True)
        print('T',i,j,'maxima',*[row[2]for row in vals],'refined',sum(int(row[5])for row in info),flush=True)
        return info,[int(row[2])for row in vals]
    with ThreadPoolExecutor(3)as pool:
        res=list(pool.map(run,range(0,241,8)))
    records=[row for a,b in res for row in a]
    assert [int(row[1])for row in records]==list(range(0,241,2))
    maxima=list(map(max,zip(*(b for a,b in res))))
    print('TOTAL',*maxima)
    assert max(maxima)<=threshold<2000000
    print('PASS',len(records),'panels of 561 pairs,',sum(int(row[3])for row in records),'coarse comparisons and',
          sum(int(row[5])for row in records),'refinements')
if __name__=='__main__':
    assert __debug__ and sys.byteorder=='little'
    with TemporaryDirectory(dir=base)as tmp:
        make(Path(tmp))
        geometry(Path(tmp))


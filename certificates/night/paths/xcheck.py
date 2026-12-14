"""Verify upper bounds using four simultaneous gains and a common third-rank charge."""
from paired_check import base,sys,subprocess,json,Path,TemporaryDirectory,ThreadPoolExecutor,cap,generate
from xprice import check,np
from chord import arb,upper,normal,cuts
cells=[(20,30,20,30,90),(30,44,44,55,44),(30,44,55,70,44),(30,44,70,1000,44),
       (30,37,30,37,44),(30,37,37,44,44),(37,44,37,44,44)]
def table(folder):
    data=json.loads((base/'rank3.json').read_text(encoding='ascii'))
    directions=data['factors']
    assert len(directions)==24 and all(type(x)is int and 0<=x<=8 for u in directions for x in u)
    assert all(b==d==0 and a<=6 and c<=6 for a,b,c,d,u in directions)
    assert [tuple(v[:5])for v in data['rows']]==cells
    with (folder/'costs.txt').open('w',encoding='ascii')as f:
        print(len(directions),file=f)
        for v in directions:print(*v,file=f)
        for l,h,q,r,k,rows in data['rows']:
            assert all(type(x)is int for x in [l,h,q,r,k])
            costs=[cap(check(p,v),l,h,q,r,k)for p,v in zip(directions,rows,strict=True)]
            # At r=1000 the second interval is unbounded. Also include the limit 0.
            if r==1000:
                for v in rows:
                    assert cap(v,l,h,q,r,k)>=cap(v[:14]+[0]*12+v[26:],l,h,q,r,k)
            print(l,h,q,r,k,k,k,k,k,*costs,file=f)
    print('PASS',len(cells),'regions',len(directions),'prices per region, 21157 vertices each',flush=True)
def common(folder):
    vals=np.full((121,11,11),8000000,dtype=np.int64)
    for k in range(121):
        T=arb(k)/10
        for i in range(10):
            for j in range(i,11):
                a,b=arb(cuts[i+1])/40,arb(cuts[j+1])/40
                v=a.exp()
                if k and j<10:v=a.exp()*normal((b-a)/T-T/2)+b.exp()*normal((a-b)/T-T/2)
                vals[k,i,j]=vals[k,j,i]=min(8000000,upper(v/3))
    assert vals.min()>=0
    vals.astype('<i4').tofile(folder/'comm.bin')
def make(folder):
    table(folder)
    common(folder)
    generate(folder)
    subprocess.run([sys.executable,'-B','-c','from radial import fine,classes,prep,augment,Path;'
               'from tables import cuts;import sys;fine[:]=cuts;p=Path(sys.argv[1]);prep(p,classes);augment(p)',
               folder/'project.bin'],cwd=base.parent/'six',check=True)
    print('PASS rebuilt all projection and charge tables',flush=True)
def geometry(folder):
    exe=folder/'charged.exe'
    subprocess.run(['g++','-O3','-std=c++17',base/'charged.cpp','-o',exe],check=True)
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


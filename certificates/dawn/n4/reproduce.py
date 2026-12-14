"""Recreate the enabled integer proofs in fresh temporary storage with Arb inputs."""
from array import array
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement as comb
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import json,os,sys
import check4,rolecheck
from kernel import build
from rolekernel import compile_role
from gate_tables import init,tablefile,tables,threshold
from nodes import budget
from grids import levelgrid,transfer

assert __debug__
base=Path(__file__).resolve().parent
hulls={'A':[0,2400],'B':[2400,5000],'C':[5000,120000]}
labels=('AA','BB','CC','AB','AC','BC')
hashes={'triple':'bf5081f5e2d706c291a096a045e64cf5fdef5d7d8f4f82e9209f239929735ad9',
        'gate':'f5ba65b68846e55b3981d50a734a7247798fef3beb18b385dbd02237446cc231'}

def int_tree(x):
    if type(x)is int:return True
    if isinstance(x,list):return all(int_tree(y)for y in x)
    return isinstance(x,dict)and all(int_tree(y)for y in x.values())

def read(which):
    assert which in ('wide','paired')
    assert set(labels)=={a+b for a,b in comb('ABC',2)}
    assert list(hulls.values())==[[0,2400],[2400,5000],[5000,120000]]
    out=[]
    for name in labels:
        p=json.loads((base/'prices'/f'{which}_{name}.json').read_text(encoding='utf-8'))
        assert p['name']==name
        assert int_tree({k:v for k,v in p.items()if k!='name'})
        parts=name if name[0]!=name[1] else name[0]
        expect=[b for k in parts for b in ([hulls[k][0],120000],hulls[k])]
        assert [r['bounds'] for r in p['gates']]==expect
        if which=='wide':
            assert p['lo']==4 and check4.verify(p)==10290
            v=p['max']+sum(r['max'] for r in p['gates'])
        else:
            assert p['lo']==[0,4,2] and rolecheck.verify(p)==38416
            v=sum(f['max']for f in p['truth'])+sum(r['max'][0]+r['max'][1]+4*r['max'][2]for r in p['gates'])
        score=Fraction(v,120*p['scale'])
        assert score<Fraction(5014534,10**8)
        print('finite',which,name,'bound',score,flush=True)
        out.append(p)
    return out

def batches(which,part,prices):
    if which=='wide':
        groups=[prices] if part=='triple' else [prices[:1],prices[1:]]
        for g in groups:
            rows=([check4.truth(p) for p in g] if part=='triple' else
                   [check4.gate(p,i) for p in g for i in range(len(p['gates']))])
            yield [4],rows,g,None
    elif part=='triple':
        for j,slot in [(0,0),(1,0),(1,1),(1,2)]:
            yield [j,slot],[rolecheck.true_row(p,j) for p in prices],prices,j
    else:
        for j,limits in enumerate(([0,4],[4,32],[2,32])):
            for g in [prices[:3],prices[3:]]:
                rows=[rolecheck.gate_row(p,i,j)for p in g for i in range(len(p['gates']))]
                yield limits,rows,g,j

def commands(g,j):
    t=0
    for p in g:
        for i,r in enumerate(p['gates']):
            t+=1
            seq=levelgrid(p,i,j)
            for a,k,b in zip(seq[:1]+seq,seq,seq[1:]+seq[-1:]):
                row=[t,k,a,threshold(a),b,threshold(b),budget(k)]
                if j is not None:row.append(transfer(k,p['cuts'],r['H'][j]))
                yield row

def verify(which,part,folder,chosen=None):
    prices=read(which)
    (build if which=='wide' else compile_role)(folder,part)
    tables.A=32768 if part=='triple'else 16384
    init()
    common=folder/'inputs.bin'
    with common.open('wb')as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    digest=sha256(common.read_bytes()).hexdigest()
    assert digest==hashes[part]
    print('sha256',digest,flush=True)
    for k,(head,rows,g,j)in enumerate(batches(which,part,prices),1):
        if chosen and k not in chosen:continue
        print('batch',k,which,part,'rows',len(rows),flush=True)
        assert 1<=len(rows)<=16
        with (folder/(part+'.txt')).open('w')as f:
            print(len(rows),*head,file=f)
            for row in rows:
                assert all(type(x)is int for x in row)
                print(*row,file=f)
        args=None
        if part=='gate':
            seq=list(commands(g,j))
            count=0
            for v in sorted({z[1]for z in seq}):
                target=folder/f'g{v}.bin'
                if not target.exists():
                    with target.open('wb')as f:tablefile(v).tofile(f)
                    count+=1
                    if count%50==0:print('tables',count,flush=True)
            args=''.join(' '.join(map(str,row))+'\n'for row in seq)
        run([str(folder/(part+'.exe'))],cwd=folder,input=args,text=True,check=True)
        print('done',k,flush=True)

if __name__=='__main__':
    which,part,*choice=sys.argv[1:]
    assert part in ('gate','triple','finite')
    if part=='finite':read(which)
    else:
        os.environ['OMP_NUM_THREADS']='1'
        tmp=base/'work'
        tmp.mkdir(exist_ok=True)
        with TemporaryDirectory(dir=tmp) as fn:verify(which,part,Path(fn),set(map(int,choice)))

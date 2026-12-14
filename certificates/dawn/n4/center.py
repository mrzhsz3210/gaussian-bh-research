"""A second set of trivariate goals, retaining the seven sharpened gate bounds."""
from fractions import Fraction as F
from pathlib import Path
from array import array
from hashlib import sha256
from tempfile import TemporaryDirectory
from subprocess import run
import os,sys
from reproduce import read,base,hashes,check4,rolecheck,tables,init,build,compile_role
from sharp import selected,inspect,inputs as sharp_inputs,verify as replay
from levels import old

groups={'paired':['AA','BB','CC','AB','AC','BC'],
        'a':['AA','CC','BC'],'b':['AB','AC'],'c':['BB']}
BB=360446

def inputs(key):
    paired=key=='paired'
    prices={p['name']:p for p in read('paired'if paired else 'wide')}
    rows=[]
    for name in groups[key]:
        p=prices[name]
        if paired:
            total=sum(g['max'][0]+g['max'][1]+4*g['max'][2]for g in p['gates'])
            u=216000-total-p['truth'][1]['max']
            assert p['scale']==36000 and u<p['truth'][0]['max']
            p['truth'][0]['max']=u
            rows.append(rolecheck.true_row(p,0))
        else:
            assert p['scale']==60000
            idx=selected[name]
            diff=p['max']+sum(g['max']for g in p['gates'])-360647
            for j,i in enumerate(idx):p['gates'][i]['max']-=(diff+j)//len(idx)
            assert p['max']+sum(g['max']for g in p['gates'])==360647
            if name=='BB':
                assert p['gates'][1]['max']==36781
                p['gates'][1]['max']-=140
            u=(BB if name=='BB' else 360396)-sum(g['max']for g in p['gates'])
            assert u<p['max']
            p['max']=u
            rows.append(check4.truth(p))
        print('target',key,name,u,flush=True)
    return ([0,0] if paired else [4]),rows

def gate_data():
    head,rows,args=sharp_inputs('gate')
    row=rows[2]
    assert row[-1]==2*36781 and row[:2]==[2400,5000]
    row[-1]-=2*140
    print('target BB gate 2',row[-1]//2,flush=True)
    return head,[row],[(1,*rest) for i,*rest in args if i==3]

def verify(key,folder):
    if key=='gate':return replay('gate',folder,gate_data())
    head,rows=inputs(key)
    (compile_role if key=='paired' else build)(folder,'triple')
    with (folder/'triple.txt').open('w')as f:
        print(len(rows),*head,file=f)
        for row in rows:
            assert all(type(x)is int for x in row)
            print(*row,file=f)
    tables.A=32768
    init()
    common=folder/'inputs.bin'
    with common.open('wb')as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    assert sha256(common.read_bytes()).hexdigest()==hashes['triple']
    print('sha256',hashes['triple'],flush=True)
    run([str(folder/'triple.exe')],cwd=folder,check=True)

def audit():
    assert sorted(groups['a']+groups['b']+groups['c'])==sorted(groups['paired'])
    for key in groups:
        _,rows=inputs(key)
        log=(base/'logs'/f'center_{key}.txt').read_text(encoding='utf-8-sig').splitlines()
        i=log.index('sha256 '+hashes['triple'])
        print(inspect('triple',rows,[],log[i+1:]))
    _,rows,args=gate_data()
    log=(base/'logs'/'center_gate.txt').read_text(encoding='utf-8-sig').splitlines()
    i=log.index('sha256 '+hashes['gate'])
    assert log[-1]==inspect('gate',rows,args,log[i+1:-1])
    print(log[-1])
    U=F(BB,7200000)
    pair=F(503818410302543,10066329600000000)
    assert max(old['trio'],old['regular'],pair,F(216000,4320000),F(360396,7200000))<U==F(180223,3600000)
    gap=F(5014534,10**8)-U
    left=gap-F(552,10**7)*(F(21,20)+F(46,100))
    right=gap-F(527,10**7)*(20*U+F(501,500)*F(229,150)-F(19,20))
    assert min(left,right)>0
    print('PASS center',U,'margins',left,right)

if __name__=='__main__':
    key=sys.argv[1]
    if key=='audit':audit()
    else:
        os.environ['OMP_NUM_THREADS']='1'
        (base/'work').mkdir(exist_ok=True)
        with TemporaryDirectory(dir=base/'work')as tmp:verify(key,Path(tmp))

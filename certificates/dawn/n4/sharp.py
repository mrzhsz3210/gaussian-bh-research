"""Check stricter goals for a small subset of the same integer certificates."""
from kernel import replace,gate_source,flags
from subprocess import run
from pathlib import Path
from array import array
from fractions import Fraction as F
from tempfile import TemporaryDirectory
from hashlib import sha256
from math import comb
import sys,os
from levels import old
from reproduce import read,base,hashes,check4,rolecheck
from rolekernel import compile_role
from grids import levelgrid
from gate_tables import tables,init,threshold,tablefile
from nodes import budget

def sharp_source():
    s=replace(gate_source(),'node.pos==5000||node.pos==2400||',
              'node.pos==5000||node.pos==2400||node.pos==119996||b-a<=n/32||')
    return replace(s,'node.extra=(amount*P+249)/250;', '''if(sign>0){
                I joint=0,drop=0;
                for(int i=0;i<=6;i++){
                    drop=max(drop,-tail[i]);
                    for(int j=0;j<=6;j++)
                        joint=max(joint,current->S[i][j]+tail[i]+tail[j]);
                }
                amount=min(amount,joint+(drop+9)/10);
            }
            node.extra=(amount*P+249)/250;''')

def compile_gate(folder):
    run(flags+['-x','c++','-','-o',str(folder/'gate.exe')],input=sharp_source().encode(),check=True)

# Reduce only these gate bounds in the unlabelled price tables.
selected={'AA':[0],'BB':[0,1],'CC':[1],'AB':[2],'AC':[2],'BC':[0]}
extra=[5950,5980,6020,6050,116875,117125,117875,117975,118025,118050,
       118850,118875,118890,118910,118925,118950,118980,118995,
       119005,119020,119050,119150]

def inputs(part):
    args=[];rows=[]
    if part=='triple':
        for p in read('paired'):
            assert p['scale']==36000
            price=sum(g['max'][0]+g['max'][1]+4*g['max'][2]for g in p['gates'])
            t=216388-price-p['truth'][1]['max']
            assert t<p['truth'][0]['max']
            p['truth'][0]['max']=t
            rows.append(rolecheck.true_row(p,0))
            print('new triple',p['name'],t,flush=True)
        head=[0,0]
    else:
        assert part=='gate'
        for p in read('wide'):
            assert p['scale']==60000
            keys=selected[p['name']]
            diff=p['max']+sum(g['max']for g in p['gates'])-360647
            assert diff>0 and len(set(keys))==len(keys)
            for n,i in enumerate(keys):
                g=p['gates'][i]
                g['max']-=(diff+n)//len(keys)
                rows.append(check4.gate(p,i))
                print('new gate',p['name'],i+1,g['max'],flush=True)
                seq=levelgrid(p,i,None)
                if p['name']=='AC':
                    assert g['bounds'][0]<min(extra)<max(extra)<g['bounds'][1]
                    seq=sorted(set(seq+extra))
                for a,k,b in zip(seq[:1]+seq,seq,seq[1:]+seq[-1:]):
                    args.append((len(rows),k,a,threshold(a),b,threshold(b),budget(k)))
            assert p['max']+sum(g['max']for g in p['gates'])==360647
        head=[4]
    return head,rows,args

def verify(part,folder,data=None):
    head,rows,args=inputs(part) if data is None else data
    if part=='gate':compile_gate(folder)
    else:compile_role(folder,'triple')
    with (folder/(part+'.txt')).open('w')as f:
        print(len(rows),*head,file=f)
        for row in rows:
            assert all(type(x)is int for x in row)
            print(*row,file=f)
    tables.A=32768 if part=='triple'else 16384
    init()
    common=folder/'inputs.bin'
    with common.open('wb')as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    assert sha256(common.read_bytes()).hexdigest()==hashes[part]
    print('sha256',hashes[part],flush=True)
    for j,k in enumerate(sorted({r[1]for r in args}),1):
        with (folder/f'g{k}.bin').open('wb')as f:tablefile(k).tofile(f)
        if j%50==0:print('tables',j,flush=True)
    arg=''.join(' '.join(map(str,row))+'\n'for row in args)
    result=run([str(folder/(part+'.exe'))],cwd=folder,input=arg,text=True,
               capture_output=True)
    print(result.stdout,end='',flush=True)
    result.check_returncode()
    print(inspect(part,rows,args,result.stdout.splitlines()))

def inspect(part,rows,args,lines):
    if part=='gate':
        assert len(lines)==len(args)
        for line,(i,k,a,_,b,_,_)in zip(lines,args):
            v=line.split()
            assert v[:5]==['PASS',str(i),str(k),str(a),str(b)]
            assert v[5::2]==['depth','boxes','top','target']
            assert int(v[8])>0 and int(v[6])in (32,64,128,256,512,1024,2048,4096,8192)
            assert int(v[10])<int(v[12])==tables.P*rows[i-1][-1]
        count=sum(int(z.split()[8]) for z in lines)
        depth=max(int(z.split()[6]) for z in lines)
    else:
        depth=count=next_boxes=0
        for line in lines[:-len(rows)-1]:
            v=line.split()
            assert v[::2]==['stage','boxes','children']
            n,m,t=map(int,v[1::2])
            assert n==(2*depth if depth else 32) and (not depth or m==next_boxes) and m>0
            depth=n;count+=m;next_boxes=t
        assert depth and not next_boxes
        assert lines[-1].split()==['PASS',str(len(rows)),'rows','denominator',str(3*tables.P),'boxes',str(count)]
        for i,line in enumerate(lines[-len(rows)-1:-1]):
            v=line.split()
            assert v[::2]==['OK','upper','target'] and int(v[1])==i+1
            assert int(v[3])<int(v[5])==3*tables.P*rows[i][-1]
    return f'PASS improved {part} rows {len(rows)} nodes {len(args)} boxes {count} depth {depth}'

def audit():
    for part in ('triple','gate'):
        _,rows,args=inputs(part)
        lines=(base/'logs'/f'sharp_{part}.txt').read_text(encoding='utf-8-sig').splitlines()
        i=lines.index('sha256 '+hashes[part])+1
        while lines[i].startswith('tables '):i+=1
        result=inspect(part,rows,args,lines[i:-1])
        assert result==lines[-1]
        print(result)

def compare():
    q=F(1,20);lo=F('0.049968');hi=F('0.050013')
    bound=max(*old.values(),F(360647,7200000),F(216388,4320000))
    assert bound==old['duoplus']
    loss=sum(k*comb(5,k-1)*((k*q-lo)/6)**(k-1)*(F(11,20)if k==2 else F(3,4)**comb(k,2))for k in range(1,7))
    assert loss<F(21,20)
    delta=F('0.05014534')-bound
    left=delta-(F(17,25)+F(21,20))*(q-lo)
    right=delta-(5-F(3,4))*(hi-q)
    assert min(left,right)>0
    print('PASS improved levels',bound,lo,hi,left,right)

if __name__=='__main__':
    part=sys.argv[1]
    if part=='levels':compare()
    elif part=='audit':audit()
    else:
        os.environ['OMP_NUM_THREADS']='1'
        (base/'work').mkdir(exist_ok=True)
        with TemporaryDirectory(dir=base/'work')as tmp:verify(part,Path(tmp))

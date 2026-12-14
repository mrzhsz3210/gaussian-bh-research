"""Check price caps without a floating point LP. Run with Python 3.11 from this directory."""
import json,sys,subprocess,os
from pathlib import Path
from layout import cases,cuts
from extract import audit,SCALE
from kernel import build

def triangular(p):
    return [p[i*5+j]+(p[j*5+i] if i!=j else 0) for i in range(5) for j in range(i,5)]

def integer_tree(x):
    if isinstance(x,list):return all(map(integer_tree,x))
    return type(x) is int and abs(x)<10**9

def enumerate_rows(path):
    w=json.loads(Path('weights.json').read_text(encoding='ascii'))
    count=tests=0
    keys=set()
    with open(path,'w',encoding='ascii') as f:
        for sl in range(5):
            for name,(sz,g,rr) in cases().items():
                m=len(sz)
                ck=cuts(name)
                assert ck[0]==0 and ck[-1]==1000000
                for k,(a,b) in enumerate(zip(ck,ck[1:])):
                    code=f'{sl}{name}{k}'
                    cert=w.pop(code)
                    assert integer_tree(cert)
                    constant,coeff,n=audit(sz,g,cert)
                    assert len(coeff)==m+len(rr)
                    tests+=n
                    count+=1
                    for j in range(4):
                        key=code+str(j)
                        assert key not in keys
                        keys.add(key)
                        start=sl*10000+2500*j
                        print(key,start,start+2500,a,b,constant,len(rr),m,file=f)
                        for e in sorted(rr):
                            p,q=coeff[e]
                            print(*rr[e],*triangular(p),*triangular(q),file=f)
                        for i in range(m):
                            p,q=coeff[i,m]
                            print(cert[2][i],*p,*q,file=f)
    assert not w
    print('prices',count,'state inequalities',tests,'subinterval rows',len(keys),flush=True)
    return keys

def summarize(lines,keys):
    unit=SCALE*10**7
    worst={}
    for line in lines:
        k,*_,num,decimal=line.split()
        keys.remove(k)
        worst[k[0]]=max(worst.get(k[0],(-1,'')),(int(num),k))
    assert not keys
    top=max(worst.values())
    for j in sorted(worst):print(j,*worst[j],worst[j][0]/unit)
    print('worst',*top,'target',5*unit,flush=True)
    assert top[0]<5*unit

def main():
    os.chdir(Path(__file__).resolve().parent)
    assert __debug__
    target=Path('run')
    target.mkdir(exist_ok=True)
    price=target/'rows.txt'
    keys=enumerate_rows(price)
    if sys.argv[1:]==['--summary']:
        summarize(Path('caps.txt').read_text(encoding='ascii').splitlines(),keys)
        return
    assert not sys.argv[1:]
    build(64,2,target/'table.bin')
    exe=target/'bound.exe'
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-ftrapv','bound.cpp','-o',exe],check=True)
    run=subprocess.run([exe,target/'table.bin',price],stdout=subprocess.PIPE,text=True)
    (target/'checked.txt').write_text(run.stdout,encoding='ascii')
    summarize(run.stdout.splitlines(),keys)
    run.check_returncode()
if __name__=='__main__':main()


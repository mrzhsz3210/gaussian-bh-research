"""Rebuild all integer costs, with an optional fresh continuous verification."""
import argparse
from pathlib import Path
from collections import Counter
import subprocess
import tempfile
import json
from rules import regions,domains,extra,row,SCALE

def integer_data():
    data=json.loads(Path('prices.json').read_text(encoding='utf8'))
    def integers(x):
        return type(x)==int or (isinstance(x,list) and all(map(integers,x)))
    assert all(map(integers,data.values()))
    rows={}
    tested=0
    for name,region in regions().items():
        for i,domain in enumerate(domains(name)):
            start=0
            for key in sorted((k for k in data if k.startswith(f'{name}{i:02d}_')),
                              key=lambda k:int(k.split('_')[1])):
                _,a,b=key.split('_')
                a,b=int(a),int(b)
                assert a==start<b<=50000
                assert 64*a%10000==0 and 64*b%10000==0
                assert extra(domain,a)==extra(domain,b-1)
                line,count=row(key,region,domain,a,b,data[key])
                rows[key]=line
                tested+=count
                start=b
            assert start==50000,(name,i)
    assert rows.keys()==data.keys()
    print('PASS integer rows',len(rows),'grouped states',tested,flush=True)
    return rows

def check(rows,log):
    scores={}
    for line in log.splitlines():
        k,*details,tot,r=line.split()
        assert k not in scores
        fields=rows[k].split()
        assert len(details)==int(fields[6])+int(fields[7])
        score=int(fields[5])*10**7+sum(int(t.split('@')[0]) for t in details)
        assert score==int(tot)<15*SCALE*10**7//4,(k,tot)
        scores[k]=score
    assert scores.keys()==rows.keys()
    for name,n in sorted(Counter(k[0] for k in scores).items()):
        best=max((k for k in scores if k[0]==name),key=scores.get)
        print(name,n,best,scores[best])
    print('PASS totals',max(scores.values()),'<',15*SCALE*10**7//4)

def rebuild(rows):
    import grid
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        grid.build(64,5,d/'grid.bin')
        (d/'rows.txt').write_text('\n'.join(rows.values())+'\n',encoding='ascii')
        exe=d/'checker.exe'
        subprocess.run(['g++','-O3','-fno-fast-math','-ffp-contract=off','-ftrapv',
                        '-Wall','-Wextra','-std=c++17','check.cpp','-o',exe],check=True)
        proc=subprocess.run([exe,d/'grid.bin',d/'rows.txt'],stdout=subprocess.PIPE,
                            encoding='ascii',check=True)
        return proc.stdout

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    rows=integer_data()
    log=Path('bounds.txt').read_text(encoding='ascii')
    check(rows,log)
    if args.full:
        observed=rebuild(rows)
        check(rows,observed)
        assert observed.splitlines()==log.splitlines()
        print('PASS fresh continuous bounds match',len(rows),'rows')

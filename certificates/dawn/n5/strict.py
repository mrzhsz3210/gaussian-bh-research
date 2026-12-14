"""Retain every baseline inequality except selected trivariate upper targets."""
from fractions import Fraction as F
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import json
import sys

import discrete
from kernels import root, flags, source
from replay import prepare, commands, check_output, text
from join import read
from gate_tables import tables

assert __debug__
here = Path(__file__).resolve().parent

def cuts(entry):
    if entry['tag']=='splitP2':
        return {0:210,2:320}
    j = {'D':2,'Q':0,'T':0,'M':1,'P':2}[entry['case']]
    return {2 if entry['tag']=='co_M0' else j:530}

def grouped(work):
    entries = json.loads((here/'prices.json').read_text())
    discrete.LIMIT = 288000
    for entry in entries:
        for i,amount in cuts(entry).items():
            entry['parts'][i]['goal'] -= amount
    discrete.inspect(entries)
    prepare(work,'triple')
    total = boxes = depth = 0
    minimum = None
    for e in entries:
        for i,slot,line,_ in commands(e,'triple'):
            if i not in cuts(e):
                continue
            (work/'triple.txt').write_text(line)
            result = run([str(work/'triple.exe')],text=True,capture_output=True,cwd=work,check=True)
            count,b,n,gap = check_output(e,i,slot,result.stdout)
            total += count
            boxes += b
            depth = max(depth,n)
            minimum = gap if minimum is None else min(minimum,gap)
            print('PASS',e['tag'],i,slot,'goal',e['parts'][i]['goal'],
                  'boxes',b,'depth',n,'gap',gap,flush=True)
    print('PASS grouped',total,boxes,depth,minimum)

def separated(work):
    inputs = root/'wide'/'inputs'
    t,tri = read(inputs/'triple.txt')
    g,gate = read(inputs/'gate.txt')
    assert t==g==5 and len(tri)==5 and len(gate)==7
    for i,keys in enumerate([[0],[1],[2,3],[4,5],[6]]):
        u = 144000-sum(gate[k][-1] for k in keys)
        assert u<tri[i][-1]
        tri[i][-1] = u
    prepare(work,'triple')
    exe = work/'separated.exe'
    run(flags+['-x','c++','-','-o',str(exe)],input=source().encode(),check=True,cwd=work)
    (work/'triple.txt').write_text('5 5\n'+''.join(map(text,tri)))
    result = run([str(exe)],text=True,capture_output=True,cwd=work)
    print(result.stdout,flush=True)
    result.check_returncode()
    lines = result.stdout.splitlines()
    den = 3*tables.P
    assert lines[-1].startswith(f'PASS 5 rows denominator {den} boxes ')
    for i,(line,row) in enumerate(zip(lines[-6:-1],tri,strict=True),1):
        v = line.split()
        assert v[:3]==['OK',str(i),'upper'] and v[4]=='target'
        assert int(v[3])<int(v[5])==den*row[-1]
        print('PASS separated',i,'goal',row[-1],'gap',int(v[5])-int(v[3]))

def levels():
    q = F(1,20)
    assert F(144000,120*24000)==F(288000,120*48000)==q
    gap = F(5014534,10**8)-q
    left = gap-(F(21,20)+F(9,20))*F(96,10**6)
    right = gap-(1+F(501,500)*F(187,120)-F(19,20))*F(90,10**6)
    assert min(left,right)>0
    print('PASS margins',left,right)

if __name__=='__main__':
    for step in sys.argv[1:] or ['grouped','separated','levels']:
        if step=='levels':
            levels()
        else:
            with TemporaryDirectory(dir=here) as folder:
                {'grouped':grouped,'separated':separated}[step](Path(folder))

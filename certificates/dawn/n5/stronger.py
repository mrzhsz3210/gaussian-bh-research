"""Additional one-alternative bounds, reusing the checked strict.py rows."""
import json
import sys
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run

import strict
from replay import prepare, commands, tablefile, check_output, nodes

assert __debug__
here = Path(__file__).resolve().parent


def increment(e):
    tag = e['tag']
    if tag in ('splitP2','extra_2'):
        return 5
    if e['case'] == 'M':
        return 0 if tag == 'co_M0' else 2
    return next(iter(strict.cuts(e)))


def grouped(work):
    entries = json.loads((here/'prices.json').read_text())
    strict.discrete.LIMIT = 287640
    for e in entries:
        for j,x in strict.cuts(e).items():
            e['parts'][j]['goal'] -= x
        e['parts'][increment(e)]['goal'] -= 360
    strict.discrete.inspect(entries)
    for kind in ('gate','triple'):
        prepare(work,kind)
        for e in entries:
            index = increment(e)
            n = len(e['domains'])
            if (index < n) != (kind=='triple'):
                continue
            if kind=='gate':
                for _,k,_ in nodes(e,index):
                    with (work/f'g{k}.bin').open('wb') as f:
                        tablefile(k).tofile(f)
            for j,slot,line,data in commands(e,kind):
                if j != index:
                    continue
                (work/f'{kind}.txt').write_text(line)
                result = run([str(work/f'{kind}.exe')],input=data,text=True,capture_output=True,cwd=work)
                if result.returncode:
                    print(result.stdout,result.stderr,flush=True)
                result.check_returncode()
                c,b,d,g = check_output(e,j,slot,result.stdout)
                print('PASS',e['tag'],kind,j,slot,'checks',c,'boxes',b,'depth',d,'gap',g,flush=True)


def separated(work):
    inputs = strict.root/'wide'/'inputs'
    t,tri = strict.read(inputs/'triple.txt')
    g,gate = strict.read(inputs/'gate.txt')
    assert t==g==5 and len(tri)==5 and len(gate)==7
    for i,keys in enumerate([[0],[1],[2,3],[4,5],[6]]):
        u = 144000-sum(gate[k][-1] for k in keys)
        assert u<tri[i][-1]
        tri[i][-1] = u
    prepare(work,'triple')
    exe = work/'separated.exe'
    src = strict.source()
    assert src.count(">=3*P*goal[f]")==2
    src = src.replace(">=3*P*goal[f]",">=3*P*(goal[f]-extra)")
    src = src.replace("I maxima[F];","I maxima[F],extra;")
    src = src.replace("total+=candidates.size();","extra=n<8192?180:0;total+=candidates.size();")
    run(strict.flags+['-x','c++','-','-o',str(exe)],input=src.encode(),check=True,cwd=work)
    (work/'triple.txt').write_text('5 5\n'+''.join(map(strict.text,tri)))
    result = run([str(exe)],text=True,capture_output=True,cwd=work)
    print(result.stdout,flush=True)
    result.check_returncode()
    lines = result.stdout.splitlines()
    den = 3*strict.tables.P
    assert lines[-1].startswith(f'PASS 5 rows denominator {den} boxes ')
    for i,(line,row) in enumerate(zip(lines[-6:-1],tri,strict=True),1):
        v = line.split()
        assert v[:3]==['OK',str(i),'upper'] and v[4]=='target'
        assert int(v[3])+33*den<int(v[5])==den*row[-1]
        print('PASS separated',i,'goal',row[-1],'reduction',(int(v[5])-int(v[3])-1)//den)


def levels():
    U = F(144000-33,120*24000)
    assert F(287640,120*48000) < U < F(1,20)
    gap = F('0.05014534')-U
    down = gap-(F('1.00667')+F('0.3386'))*F('0.0001165')
    up = gap-(20*U+F('1.002')*F(187,120)-F('1.0065'))*F('0.0001')
    assert down > 0 and up > 0
    print('PASS center',U,'left',down,'right',up)


if __name__=='__main__':
    for step in sys.argv[1:] or ['grouped','separated','levels']:
        if step=='levels':
            levels()
            continue
        with TemporaryDirectory(dir=here) as folder:
            {'grouped':grouped,'separated':separated}[step](Path(folder))


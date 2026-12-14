"""Replay the trivariate bounds for six tests at q = 1/20."""
from array import array
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import json
import sys
from discrete import expand, inspect, geometry
from kernels import compile_kernel
from gate_tables import init, tables, tablefile, threshold
from nodes import budget
from verify import grid

assert __debug__
digests = {
    'triple': 'bf5081f5e2d706c291a096a045e64cf5fdef5d7d8f4f82e9209f239929735ad9',
    'gate': 'f5ba65b68846e55b3981d50a734a7247798fef3beb18b385dbd02237446cc231'}

def prepare(work,kind):
    compile_kernel(work,kind)
    init()
    if kind == 'triple':
        tables.A = 32768
    path = work/'inputs.bin'
    with path.open('wb') as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    tables.A = 16384
    assert sha256(path.read_bytes()).hexdigest() == digests[kind]

def nodes(entry,i):
    _,low,high = entry['gates'][i//len(entry['domains'])-1]
    mesh = {k for group in grid() for k in group}
    mesh.update([60,120,300,950,1050,1150,1350,1550,1750,2150,2500,2700,2900,3100,3300,
                 3500,3700,3900,4100,4300,4400,4600,4700,4900,5000,5200,5300,5500,5600,
                 5800,5900,6100,112500,113500])
    mesh.update(entry['parts'][i].get('extra',[]))
    points = sorted(t for t in mesh if low<=t<=high)
    assert points[0] == max(low,10) and points[-1] == min(high,119990)
    return list(zip(points[:1]+points,points,points[1:]+points[-1:]))

def slots(p):
    lo,hi,a,b = p['bounds']
    if p['mode'] != 1 or b <= lo:
        return (0,)
    if hi <= a:
        return (2,)
    return (0,1,2)

def text(row):
    return ' '.join(map(str,row))+'\n'

def commands(entry,kind):
    n = len(entry['domains'])
    geometry(entry)
    for i,p in enumerate(entry['parts']):
        if (i<n) != (kind=='triple'):
            continue
        arr = expand(p)+sum(p['price'],[])
        if kind == 'triple':
            for slot in slots(p):
                line = [*p['bounds'],p['mode'],slot,*arr,p['goal']]
                yield i,slot,text(line),''
        else:
            _,a,b = entry['gates'][i//n-1]
            line = [1,*p['bounds'],a,b,*arr,p['K'],p['goal']]
            data = ''.join(text([1,t,l,threshold(l),u,threshold(u),budget(t)]) for l,t,u in nodes(entry,i))
            yield i,None,text(line),data

def check_output(entry,i,slot,out):
    p = entry['parts'][i]
    rows = [line.split() for line in out.splitlines()]
    assert rows and all(row[0] not in ('FAIL','FAILED') for row in rows)
    if slot is not None:
        assert rows[-1][:6] == ['PASS','1','rows','denominator',str(tables.P),'boxes']
        r = rows[-2]
        assert r[:3] == ['OK','1','upper'] and r[4]=='target'
        assert int(r[3]) < int(r[5]) == tables.P*p['goal']
        n,boxes,pending = 32,0,None
        for row in rows[:-2]:
            assert row[::2] == ['stage','boxes','children']
            assert int(row[1]) == n <= 8192
            assert int(row[3]) > 0 and pending in (None,int(row[3]))
            boxes += int(row[3])
            pending = int(row[5])
            n *= 2
        assert pending == 0 and boxes == int(rows[-1][6])
        return 1,boxes,n//2,int(r[5])-int(r[3])
    w = expand(p)
    twice = p['price'][1] != p['price'][2] or any(w[7*a+b]!=w[7*b+a] for a in range(7) for b in range(a))
    expected = [v for v in nodes(entry,i) for _ in range(1+int(twice))]
    for row,(l,t,u) in zip(rows,expected,strict=True):
        assert row[:5] == ['PASS','1',str(t),str(l),str(u)]
        assert row[5::2] == ['depth','boxes','top','target']
        assert int(row[10]) < int(row[12]) == tables.P*p['goal']
        assert int(row[6]) in {2**k for k in range(5,14)} and int(row[8]) > 0
    return (len(rows),sum(int(row[8]) for row in rows),max(int(r[6]) for r in rows),
            min(int(r[12])-int(r[10]) for r in rows))

def verify(work,kind,entries):
    prepare(work,kind)
    if kind == 'gate':
        keys = {k for e in entries for i in range(len(e['domains']),len(e['parts'])) for _,k,_ in nodes(e,i)}
        for k in sorted(keys):
            with (work/f'g{k}.bin').open('wb') as f:
                tablefile(k).tofile(f)
    count = boxes = 0
    for e in entries:
        for i,slot,line,data in commands(e,kind):
            (work/(kind+'.txt')).write_text(line)
            proc = run([str(work/(kind+'.exe'))],input=data,text=True,cwd=work,capture_output=True)
            if proc.returncode:
                print(proc.stdout,proc.stderr,flush=True)
                proc.check_returncode()
            c,b,n,gap = check_output(e,i,slot,proc.stdout)
            count += c
            boxes += b
            print('PASS',e['tag'],kind,i,slot,'checks',c,'boxes',b,'depth',n,'gap',gap,flush=True)
    print('PASS',kind,'checks',count,'boxes',boxes,flush=True)

if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    plans = json.loads((here/'prices.json').read_text(encoding='utf-8'))
    order = sys.argv[1:] or ['states','triple','gate']
    for step in order:
        if step == 'states':
            inspect(plans)
        else:
            assert step in digests
            with TemporaryDirectory(dir=here) as temp:
                verify(Path(temp),step,plans)

"""Recount all initial angular boxes, check each printed bound and refine gate output."""
from itertools import combinations_with_replacement as comb
from pathlib import Path
from hashlib import sha256
from check import read

assert __debug__
A=read('first')
B=read('second')
assert sha256(Path('../price/inputs.bin').read_bytes()).hexdigest()=='d4b3cddae5fa3b60e88aa583a2ccf0a78ca5f328a382415c84cf1a4afcdd964b'
total=0
for mode in ('00','10','11','12'):
    path=Path('v'+mode+'.txt')
    assert path.read_text()==Path('trap'+mode+'.txt').read_text()
    rows=iter(path.read_text().splitlines())
    expected=0
    for i,j,k in comb(range(32),3):
        if k>i+j+1 or i+j+k>=64:continue
        if mode=='00':expected+=int(i<2 and j>=3 and k>=5)
        else:expected+=int(i>=3 and (i,j,k)[int(mode[1])]>=5)
    level,boxes=32,0
    while expected:
        t=next(rows).split()
        assert t[:5]==['stage',str(level),'boxes',str(expected),'children']
        boxes+=expected
        expected=int(t[5])
        level*=2
        assert level<=16384
    gaps=[]
    for i,row in enumerate(A if mode=='00' else B,1):
        t=next(rows).split()
        assert t[:3]==['OK',str(i),'upper'] and t[4]=='target'
        y,z=int(t[3]),int(t[5])
        assert y<z==3*2**30*row[-1]
        gaps.append(z-y)
    assert next(rows)==f'PASS 12 rows denominator 3221225472 boxes {boxes}' and next(rows,None) is None
    total+=boxes
    print(mode,boxes,'boxes. Min margin',min(gaps),'/ 3221225472',flush=True)
print('Total boxes',total)
gate=Path('../gate/verify.py').read_text(encoding='utf-8-sig')
assert gate.count('val*1000')==1
ns={'__name__':'gate'}
exec(compile(gate.replace('val*1000','val*10**9'),'verify.py','exec'),ns)
row=read('y2')[5]
count,bound=ns['certify'](row)
print('Y2 row 6',count,'boxes. Upper x 10^9',bound,'target x 10^9',row[-1]*10**9)
assert bound<row[-1]*10**9
print('PASS')


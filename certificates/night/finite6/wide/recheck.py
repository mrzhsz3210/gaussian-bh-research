"""Replay the integer certificates from checked inputs in temporary storage."""
from array import array
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from subprocess import run
from tempfile import TemporaryDirectory
import sys
from check import verify,compare,check,read
from gate_tables import init,tablefile,threshold,tables
from nodes import budget,lists
from verify import DIGEST
from build import flags,source
from local import localized
import refine

def grids():
    a,b,c,d,e,f=lists()
    tail=[114000,114250,114500,114750,115000,115250,115500,115750,
          116000,116250,116500,116750,117000,117250,117500,117750,
          117875,118000,118125,118250,118375,118500,118625,118750,
          118875,119000,119125,119250,119375,119500,119625,119750,
          119875,119990]
    e=sorted(e+[100500,103500,106000,108000,109750,111250,112500,113500])
    return [a,b,[k for k in c if k<=114000],d+[2450],
            [k for k in e if k<=114000],[2450]+[k for k in f if 2450<k<=114000],tail]

def truth(work):
    refine.prepare(work)
    copyfile('inputs/triple.txt',work/'triple.txt')
    run([str(work/'triple.exe')],cwd=work,check=True)

def gates(work,rows):
    init()
    base=work/'inputs.bin'
    with base.open('wb') as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    check(sha256(base.read_bytes()).hexdigest()==DIGEST)
    print('input sha256',DIGEST,flush=True)
    copyfile('inputs/gate.txt',work/'gate.txt')
    _,price=read('inputs/gate.txt')
    grids0=grids()
    check(len(price)==len(grids0))
    for v,seq in zip(price,grids0):
        check(sorted(set(seq))==seq and seq[0]==max(10,v[0]) and seq[-1]==min(119990,v[1]))
    last=None
    count=boxes=0
    exe=work/'gate.exe'
    for j in rows:
        local=(j>=4)
        if local!=last:
            code=localized() if local else source()
            code=code.replace('n==4096','n==8192').replace('n<=4096','n<=8192')
            run(flags+['-x','c++','-','-o',str(exe)],input=code.encode(),check=True)
            last=local
        seq=grids0[j-1]
        for a,k,b in zip(seq[:1]+seq,seq,seq[1:]+seq[-1:]):
            path=work/f'g{k}.bin'
            with path.open('wb') as f:tablefile(k).tofile(f)
            arg=f'{j} {k} {a} {threshold(a)} {b} {threshold(b)} {budget(k)}'
            result=run([str(exe)],cwd=work,input=arg,text=True,capture_output=True)
            print(result.stdout.strip(),flush=True)
            result.check_returncode()
            values=result.stdout.split()
            check(values[:5]==['PASS',str(j),str(k),str(a),str(b)])
            check(int(values[10])<int(values[12])==tables.P*price[j-1][-1])
            path.unlink()
            count+=1
            boxes+=int(values[8])
    print('PASS gate rows',*rows,'nodes',count,'boxes',boxes,flush=True)

if __name__=='__main__':
    upper=verify()
    args=sys.argv[1:]
    with TemporaryDirectory(dir='.') as folder:
        dest=Path(folder).resolve()
        if not args or args==['triple']:truth(dest)
        if args!=['triple']:
            rows=list(map(int,args)) if args and args!=['gate'] else list(range(1,8))
            check(rows==sorted(set(rows)) and 1<=rows[0]<=rows[-1]<=7)
            gates(dest,rows)
    compare(upper)


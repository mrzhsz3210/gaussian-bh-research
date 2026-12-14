"""Run from this directory. Build and verify in temporary storage."""
from array import array
from hashlib import sha256
from pathlib import Path
from shutil import copyfile
from subprocess import run
from tempfile import TemporaryDirectory
import sys
from gate_tables import init,tablefile,threshold
from tables import common,level
from join import read,check,verify

DIGEST='f5ba65b68846e55b3981d50a734a7247798fef3beb18b385dbd02237446cc231'

def grid():
    return [
        [10,200,400,600,800,900,975,1000,1025,1100,1250,1450,1650,1800,1950,2000,2100,2250,2400],
        [2400,2600,2800,3000,3200,3400,3600],
        [3600,3800,4000,4200,4500,4800],
        [4800,5100,5400,5700,6000],
        [6000,6400,6800,7200,7600,8000,8400],
        [8400,9000,9600,10200,10800,11400,12000],
        [12000,13200,14400,15600,16800,18000,20000,22000,24000],
        [24000,27000,30000,33000,36000,40000,44000,48000,52000,56000,60000,64000,68000,72000,76000,80000,84000,88000,92000,96000,99000,102000,105000,107000,109000,110500,112000,113000,114000,115000,115500,116000,116500,117000,117400,117750,118000,118250,118500,119000,119300,119500,119650,119800,119875,119990],
    ]

def prepare(work,name):
    exe=work/(name+'.exe')
    run(['g++','-O3','-std=c++17','-fopenmp','-Wall','-Wextra','-fsanitize=signed-integer-overflow',
         '-fsanitize-undefined-trap-on-error',name+'.cpp','-o',str(exe)],check=True)
    copyfile(name+'.txt',work/(name+'.txt'))
    return exe

def gates(work):
    exe=prepare(work,'gate')
    _,prices=read('gate.txt')
    nodes=grid()
    check(len(prices)==len(nodes))
    count=total=0
    for i,(row,v) in enumerate(zip(prices,nodes),1):
        check(v==sorted(set(v)) and v[0]==max(10,row[0]) and v[-1]==min(row[1],119990))
        for left,k,right in zip(v[:1]+v,v,v[1:]+v[-1:]):
            path=work/('g'+str(k)+'.bin')
            with path.open('wb') as f:tablefile(k).tofile(f)
            args=f'{i} {k} {left} {threshold(left)} {right} {threshold(right)}'
            res=run([str(exe)],cwd=work,input=args,text=True,capture_output=True)
            print(res.stdout.strip(),flush=True)
            res.check_returncode()
            values=res.stdout.split()
            check(values[:5]==['PASS',str(i),str(k),str(left),str(right)])
            total+=int(values[8])
            count+=1
            path.unlink()
    print('PASS gate nodes',count,'boxes',total,flush=True)

def main():
    check(sys.argv[1:] in ([],['gate'],['triple']))
    verify()
    init()
    with TemporaryDirectory(dir='.') as folder:
        dst=Path(folder).resolve()
        base=dst/'inputs.bin'
        with base.open('wb') as f:
            array('q',common()).tofile(f)
            level().tofile(f)
        check(sha256(base.read_bytes()).hexdigest()==DIGEST)
        print('input sha256',DIGEST,flush=True)
        if 'gate' not in sys.argv[1:]:
            exe=prepare(dst,'triple')
            run([str(exe)],cwd=dst,check=True)
        if 'triple' not in sys.argv[1:]:
            gates(dst)

if __name__=='__main__':main()


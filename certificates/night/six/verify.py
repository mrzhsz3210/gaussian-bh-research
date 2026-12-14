"""Rebuild and check the 2.5 separation certificate. Run with py -3.11 verify.py."""
from fractions import Fraction as Q
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os
import sys

here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path[:0]=[str(root/".deps"),str(root/"advance/critical"),str(root/"next/seven")]
sys.dont_write_bytecode=True
os.environ["OPENBLAS_NUM_THREADS"]="1"
from chamber import ball,g,setup
from one4 import coeff
from tables import gate2,make,require,scale

mu=Q(23,25)
c=coeff("0 -1/66 -14/55 -141/275 -107/110 -18/25 0 0 -8/75 0 0 21/10")
goal=1880000

def write(path,tables,cut=10):
    out,A,F,C=tables
    P,L=gate2(A,cut)
    with open(path,'wb') as f:
        for v in [out,P,L,F,A[0],C]:
            require(v.min()>=0 and v.max()<2*scale)
            v.astype('<i4').tofile(f)

def verify():
    setup(4,0)(4,mu,{2:c})
    h=g(c,Q(5,2))
    require(h>0)
    print("g(5/2) =",h,flush=True)
    with TemporaryDirectory(dir=here) as temp:
        exe=Path(temp)/"project.exe"
        binary=Path(temp)/"cells.bin"
        run(["g++","-std=c++17","-O3","-ftrapv",here/"project.cpp","-o",exe],check=True)
        write(binary,make())
        run([exe,binary,"50","2",str(goal),"0","240"],check=True)
    gap=ball(Q(4,3)*(1-mu)+mu*(Q(goal,scale)-2))+6*h
    require(gap<ball(-Q(88,100000)))
    print("PASS E I - 6 <=",gap)

if __name__=="__main__":
    verify()

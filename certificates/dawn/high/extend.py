"""Continuous proof and independent discrete price audit for K=6."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'night'/'finite6'/'top'))
from certify import enter,F,read
from audit import price,pointwise

def cases():
    for n,pts in ((4,[5675,5680,5690,5700,5710,5730,5760,5810,5880,5940,5990,6100,6300]),(5,[6290,6300])):
        for a,b in zip(pts,pts[1:]):
            yield n,a,b,Path(__file__).parent/'prices'/str(n)/f'{a}.txt'

if __name__=='__main__':
    assert __debug__
    with TemporaryDirectory(dir='.') as tmp:
        total=states=0
        for n,a,b,path in cases():
            l,r,p=read(6,path)
            assert (l,r)==(F(a,10000),F(b,10000))
            cuts=sorted(abs(s-i*r/6) for s in (0,1) for i in range(7))
            states+=pointwise(6,n,r,cuts,price(13,list(map(int,p))))
            total+=enter(Path(tmp).resolve(),path,6,(n,),A=16384 if n==5 or a<5710 else 8192)
        print('PASS extended K 6 boxes',total,'states',states)

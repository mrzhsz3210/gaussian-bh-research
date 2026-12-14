"""Reassemble the original 63 pair prices with the sharper rank-three gate table."""
from pathlib import Path
from fractions import Fraction as F
import os,sys
import numpy as np
base=Path(__file__).resolve().parent
source=base.parents[1]/'night'/'finite6'/'duoplus'
sys.path.insert(0,str(source))
import check as pair

def verify(records):
    lines=Path(records).read_text(encoding='utf-8-sig').splitlines()
    assert lines[-30]=='PASS intervals 1369 M 65536 P 134217728'
    gates=pair.gatebounds()
    for i,line in enumerate(lines[-29:],16):
        b,y=map(int,line.split())
        assert b==i and 0<=y<=2000000
        gates[b]=min(gates[b],y)
    assert all(a>=b for a,b in zip(gates,gates[1:]))
    os.chdir(source)
    rows=pair.load()
    i,j,s,t,u,v,x,y=pair.discrete()
    for _,(A,B,C),r in rows:
        assert np.all(4*(A[i]+B[j])+C[s]+C[t]+C[u]+C[v]+r*y>=pair.S*x)
    print('PASS discrete',len(i)*len(rows),flush=True)
    tab=pair.inputs()
    N,R,S,T=pair.N,pair.R,pair.S,pair.T
    bidx=np.minimum(44,np.maximum(0,np.arange(N+1)-1)//(N//64))
    def upper(V,l,u):
        assert 0<=l<=u<=R
        return int(V[l*(N//R):u*(N//R)+1].max())
    scores=[]
    for n,((a,b,c,d,e,f),w,r) in enumerate(rows,1):
        A,B,C=[pair.expectations(z,tab) for z in w]
        C+=np.array([-(-20*r*y*T//S) for y in gates],dtype=np.int64)[bidx]
        z=4*(upper(A,a,b)+upper(B,c,d))+upper(C,e,f)
        z+=upper(C,max(e,a-f),min(R,b+f))
        z+=upper(C,max(e,c-f),min(R,d+f))
        z+=upper(C,max(e,a-d-f,c-b-f),min(R,b+d+f))
        scores.append(z)
        print('row',n,'numerator',z)
    center=F(1,20)+F(max(scores),4*S*T*7200)
    print('peak row',scores.index(max(scores))+1,'center',center,'display',float(center))
    assert center<F(50055,10**6)
    print('PASS')

if __name__=='__main__':
    assert __debug__
    verify(sys.argv[1]if len(sys.argv)>1 else base/'logs'/'duogate.txt')

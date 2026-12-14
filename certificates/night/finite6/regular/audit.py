"""Additional angular bands for the same triple-plus-singleton inequalities."""
import sys
from pathlib import Path
trio=Path(__file__).resolve().parent.parent/'trio'
sys.path.insert(0,str(trio))
from verify_trio import np,inputs,expectations,Q,N,S,T,R,discrete,comparison,arb

assert __debug__
bands=((2,13),(3,14),(4,15),(6,16),(8,17),(9,18),(10,19))
def run():
    seen={band:set() for band in bands}
    costs=[]
    data=(trio/'costs.txt').read_text(encoding='utf-8-sig').strip().splitlines()
    assert data[-66]=='PASS intervals 5159 M 8192 N 8192'
    for s in data[-65:]:
        i,x,y=map(int,s.split())
        assert i==len(costs) and 0<=x<=S and 0<=y<=S
        if i:assert x<=costs[-1][0] and y<=costs[-1][1]
        costs.append((x,y))
    tab=inputs()
    idx=np.minimum(R//2,np.maximum(np.arange(N+1)-1,0)//(N//R))
    total=best=0
    for line in Path('prices.txt').read_text().splitlines():
        items=list(map(int,line.split()))
        assert len(items)==62 and max(map(abs,items))<=121*S
        a,b,c,d=items[:4]
        assert 0<=c<d<=R
        seen[a,b].update(range(c,d))
        P,Qp,x,y=items[4:32],items[32:60],*items[60:]
        assert min(x,y)>=0
        total+=discrete(P,Qp,x,y)
        H=expectations(P,tab)
        z=np.array([-(-2*(x*u+y*v)*T//S) for u,v in costs],dtype=np.int64)
        F=expectations(Qp,tab)+z[idx]
        A,B,C,D=[t*(N//R) for t in (a,b,c,d)]
        score=3*int(H[A:B+1].max())+int(F[C:D+1].max())+2*int(F[C:min(N,D+B)+1].max())
        print('region',a,b,c,d,'numerator',score)
        best=max(best,score)
    assert all(s==set(range(R)) for s in seen.values())
    center=Q(best,3*S*T*7200)
    print('states',total,'center',center,'display',float(center))
    mid=Q(1,20)
    for l,r,k in [(Q(49960,10**6),mid,Q(11,5)),(mid,Q(50016,10**6),Q(8))]:
        val=comparison(l)
        u=center+k*(r-l)
        print('levels',l,r,'upper',u,'lower',val.str(20))
        assert arb(u.numerator)/u.denominator<val
    print('PASS')
if __name__=='__main__':run()


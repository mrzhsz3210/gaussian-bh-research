"""Two singleton switches paired with a truth from the three-point group."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'duo'))
import gates as g
from gates import arb,np,Q,L,M,P,J,integral,z

assert __debug__
g.N=N=M
xs=[z(arb(k)/120) for k in range(1,4)]
for x,k in zip(xs,(30,18,13)):
    assert (-x*x/2).exp()/2<arb(1)/k
eps=Q(7,1000)
err=120*((Q(1,30)+Q(1,18)+Q(1,13))/M+Q(3,2*P)+(Q(1,30)+Q(1,18))/(2*N))
err+=40*(Q(1,13*M)+Q(1,2*P)+Q(1,26*N))
assert err+Q(3,1000)<eps
R=128
def update(k,upper):
    y=z(arb(k)/L)
    a,b,c=(integral(x,y) for x in xs)
    base=(k-L)*(J//L)
    A=40*c+base
    tail=np.maximum.accumulate(A[::-1])[::-1]
    for j,f in enumerate((120*(2*a-b),120*(a+b-c))):
        rest=np.maximum.accumulate(f[::-1])[::-1]
        for h in range(R//2+1):
            m=max(0,h*(N//R)-1)
            top=max(int((f[:m+1]+tail[:m+1][::-1]).max()),int(rest[m])+int(tail[0]))
            upper[j][h]=max(upper[j][h],top)
def main():
    best=[[0]*(R//2+1) for _ in range(2)]
    l=L//160
    count=0
    while l<L:
        k=min(L,l+l//1000)
        if k!=L:update(k,best)
        l=k;count+=1
        if count%500==0:print('progress',count,k,flush=True)
    print('PASS intervals',count,'M',M,'N',N)
    for k,values in enumerate(zip(*best)):
        print(k,*[-(-10**6*(Q(x,J)+eps)//1) for x in values])
if __name__=='__main__':main()


"""Certify the discrete replacement lemma and its large-size constants."""
from flint import arb,ctx
from fractions import Fraction as F
ctx.prec=128
log=lambda x:arb(x).log()
n=512
l=[arb(0)]+[log(i) for i in range(1,n+2)]
c=4*l[2]
def W(a,b):
    return (a+b)*((a+b)*l[a+b]-a*l[a]-b*l[b])
w=[arb(0)]+[W(i,1) for i in range(1,n+1)]
g=[w[i]-i*c for i in range(n+1)]
assert all(g[i+1]>g[i] for i in range(1,n))
def check(a,b):
    s=a+b
    goal=g[a]+g[b]
    j,k=a,s
    while j+1<k:
        m=(j+k)//2
        if g[m]<goal:j=m
        else:k=m
    def I(i):
        d=s-i
        return d*w[i]+c*(d*(d-1)//2)-W(a,b)
    assert g[j]<=goal<=g[k]
    den=g[k]-g[j]
    v=((g[k]-goal)*I(j)+(goal-g[j])*I(k))/den
    assert v>0,(a,b,v)
    return v/(a*b)
def small():
    low=arb(1)
    count=0
    for s in range(4,n):
        for b in range(2,s//2+1):
            low=low.min(check(s-b,b))
            count+=1
    print('PASS 4 <= a+b < 512, pairs',count,'min expected gain/(ab)',low.str(15))
def large():
    assert arb('2.772')<c<arb('2.773') and l[2]<arb('.694')
    assert arb('6.23')<l[512]<arb('6.24') and 9*(l[3]-l[2])-2<arb('1.65')
    assert l[4]<arb('1.39') and l[32]<arb('3.47')
    assert l[2]>arb('.69') and l[64]<arb('4.16')
    assert (l[2]+arb('1.65'))/2 < arb('1.18')
    assert (l[5]+arb('1.65'))/5 < arb('.66')
    assert (l[33]+arb('1.65'))/33 < arb('.16')
    L=F(623,100)
    base=F(1772,1000)-F(3,512)
    U=F(624,100)
    assert base-4*(U+F(614,1000))/512>F(16,10)
    assert base-32*(U+F(614,1000))/512>F(13,10)
    assert base-(L+F(614,1000))*F(694,1000)/(L-F(1467,1000))-(U+F(614,1000))/512>F(3,4)
    assert L-F(139,100)+F(99,100)-F(118,100)>F(84,100)*(L-F(77,100))
    assert L-F(347,100)+F(93,100)-F(66,100)>F(55,100)*(L-F(77,100))
    assert F(119,100)*64>(1+2*F(416,100))*(F(416,100)+F(165,100))
    print('PASS large-size inequalities')
def winners():
    for K in (16,17,18,20,30,40,50,100,200,500):
        vals=[(K-i)*w[i]+c*((K-i)*(K-i-1)//2) for i in range(1,K+1)]
        j=max(range(K),key=lambda i:vals[i])
        assert all(j==i or vals[j]>v for i,v in enumerate(vals))
        print('K',K,'large block',j+1,'coefficient', (vals[j]/(K*K*arb(1).exp())).str(15))
if __name__=='__main__':
    assert __debug__
    small()
    large()
    winners()

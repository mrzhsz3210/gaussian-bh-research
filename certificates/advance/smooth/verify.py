"""Rational bounds for positive definite examples with analytic, dominated alternatives."""
from fractions import Fraction as F
from math import comb, factorial

assert __debug__
Q=F(1,2500)

def report(a,b,label):
    lo=a.numerator*10**6//a.denominator
    hi=-(-b.numerator*10**6//b.denominator)
    assert lo>hi
    print(label,lo,'>',hi,'in millionths')

def factor(r,n,m):
    return F(n,n+m)*(1+sum(F(r,n+j*r) for j in range(1,m+1)))

def grid(K,c=F(11,10),w=F(1,5)):
    j=0
    while c**j<K:j+=1
    return c/(1-w/2)*(1+Q*c*(j+1)/w)

def block(k,n,m):
    r,d=divmod(k,n+m)
    return F(d,k)+F(k-d,k)*(1-2*r*Q)*factor(r,n,m)

assert sum(F(1,factorial(j)) for j in range(7))>F(27,10)
assert F(27,10)**4>50
assert sum(F(1,factorial(j)) for j in range(7))+F(8,7*factorial(7))<F(272,100)
for l,u,n,m in [(8,60,3,1),(61,1000,5,2),(1001,9999,20,7)]:
    def margin(k):
        upper=1+4*Q*(k*k-1)/45 if k<=60 else grid(k)
        return block(k,n,m)-upper
    value,k=min((margin(k),k) for k in range(l,u+1))
    report(value, F(0), f'{l}..{u} min gap at {k}')
report(F(919,1000)*(1-60*Q)*factor(30,20,7),grid(10**16,F(7,6),F(1,3)),'10000..10^16')

r,n,m=100000,3000000,6000
D=r*(n+m)
j0=m//5
v=(m+j0)//2+1
assert 2*v>m+j0 and j0<v<m
h=Q/D
a=(n+m*r)*h
b=a+n*h
w=a-(n+v*r)*h
p=sum(comb(r-1,j)*(-a-b)**j for j in range(4))
assert 0<p<1 and 0<w<a<b<1-a
err=(3*Q)**2/(1-3*Q)
full=factor(r,n,m)
first=F(n+j0,n+m)*factor(r,n,j0)
lower=(p-err)*full+p*(r-1)*w*first
report((1-F(D,10**16))*(1-Q)*lower,F(544,100),'K >= 10^16')

# Additional finite checks of sufficient clipping cutoffs in small models.
count=0
for r in range(2,10):
    for n in range(1,8):
        for m in range(2,11):
            for j in range(m+1):
                for cutoff in range((m+j)//2+1,m+2):
                    # Units are h. The special block clips at cutoff's
                    # threshold + 1/2. Inactive entries can be taken as infinity.
                    B=n+m*r+1
                    bins=[2*(n+s*r) if s<=j else 2*B for s in range(1,m+1)]
                    for s in range(1,m+1):
                        bins += [2*(n+s*r)]*(r-2)
                        bins += [min(2*(n+s*r),2*(n+cutoff*r)+1)]
                    bins += [2*(n+j*r)]*n
                    rank=max(k for k,x in enumerate(sorted(bins),1) if x<=2*k)
                    assert rank==n+j*r
                    count+=1
print('PASS',count,'finite rank checks')

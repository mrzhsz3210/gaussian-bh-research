"""An obstruction to using only the right-endpoint pair bin margins at q=1/4."""
from itertools import combinations, combinations_with_replacement, permutations
from flint import arb, fmpq_mat, fmpq
import make_arb as m

assert __debug__
m.init()
A,N=m.A,m.N
h=arb(1)/16
z=[arb(0)]+[(2*i*h-1).erfinv()*m.rt for i in range(1,5)]
pairs=list(combinations_with_replacement(range(1,6),2))
support=[tuple(map(int,b)) for b in
         '111 114 115 124 125 135 155 225 234 235 255 335 344 355 455 555'.split()]
C=[[arb(0) for _ in range(6)]for _ in range(6)]
table={}
for i,j in pairs:
    if j==5:
        C[i][j]=C[j][i]=arb(i if i<5 else 16)
        continue
    pref=[arb(i)]
    for inc in m.increments(z[i],z[j],0,arb(8)/N):
        pref.append(pref[-1]-inc)
    C[i][j]=C[j][i]=pref[3*A//8]+arb(0,8)/N
    if j==4 and i in [2,4]:
        table[i]=pref

# Each closed angular segment is bounded using monotonicity of both pair CDFs.
upper=arb(0)
for i in range(A):
    upper=upper.max(4+table[4][i]-2*table[2][i+1]+arb(24)/N)
assert upper < arb('4.12')
rho=(arb(3)/8).cos_pi()
cot=((1+2*rho)/(2-2*rho)).sqrt()
f=[(-x*x/2).exp()/(2*arb.pi()).sqrt()/h for x in z]
g=[2*m.phi(cot*v/2)-1 for v in (2*f[1]-f[2],3*f[2]/2-f[3])]

def scores(b):
    x,y,z=0,0,0
    for i,j,k in permutations(b):
        if j>=4 and k>=4 and max(j,k)==5:
            x+=i==1
            y+=i==2
        z+=(i<=2 and j<=2 and k==5)+2*(i==3 and 2<=j<=3 and k==5)
    if any(i<=r for r,i in enumerate(b,1)):
        v=fmpq(1)
    else:
        s=max([0]+[r for r,i in enumerate(b,1) if i<=r+1])
        v=fmpq(s,s+1)
    return [fmpq(x,6),fmpq(y,6),fmpq(z,12),v]

D,E,Q,H=map(list,zip(*(scores(t) for t in support)))
M=fmpq_mat([[list(combinations(b,2)).count(p) for b in support] for p in pairs]+[D])
rhs=[]
for i,j in pairs:
    mass=C[i][j]+C[i-1][j-1]-C[i][j-1]-C[i-1][j]
    rhs.append(3*(1+(i!=j))*mass)
rhs.append(g[0])
inv=M.inv()
x=[sum(arb(inv[i,j])*v for j,v in enumerate(rhs)) for i in range(16)]
assert all(y>0 for y in x)
delta=2*sum(2*C[1][k]-C[2][k] for k in (3,4))
def dot(row):
    v = fmpq_mat([row])*inv
    return sum(arb(v[0,j])*w for j,w in enumerate(rhs))
assert dot(E)<delta+g[0] and dot(Q)<1+g[1]
assert dot(H)>arb('4.13')
print('minimum normalized mass',min(x))
print('D = g1 exactly by construction',g[0])
print('E, correction + g1',dot(E),delta+g[0])
print('Q, 1 + g2',dot(Q),1+g[1])
print('relaxed RHS',dot(H),'> 4.13')
print('duplicate-model upper',upper,'< 4.12')


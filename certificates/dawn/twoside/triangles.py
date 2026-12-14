"""Cover triples using only integers after certified normal tables."""
from functools import lru_cache
from itertools import permutations
import sys
from table import A, D, P, cuts, hi, tail, run, z

Q = 10000
Z = [0]+[int((x*Q).lower().floor().unique_fmpz()) for x in z[1:]]
for i in range(1,5): assert Z[i]+1>z[i]*Q
gauss = []
for i in range(40001):
    prob = tail(A(i)/Q)
    gauss.append(hi(prob))
    assert gauss[-1]-2 < P*prob

def major(k,m,safe):
    v = Z[k]
    extra = gauss[min(40000,v+m)]
    if m<=v: return gauss[v-m]+extra
    if safe and 2*(m-v)<=40000:
        return min(P,P+2-gauss[2*(m-v)]+extra)
    return P

@lru_cache(None)
def bands(L,H):
    # Every row of indices L through H-1 is enclosed by these prices.
    return [(min(a),max(b),max(m),max(n)) for group in zip(*rows[L:H])
            for a,b,_,m,n in [zip(*group)]]

def ordered(r,a,b,sign):
    l,h = r
    x,y = a
    u,v = b
    den = D*D-h*h
    if sign==1:
        A0,A1 = x*D-v*h,y*D-u*l
        B0,B1 = u*D-y*h,v*D-x*l
        e = D*(y*y+v*v)-2*l*x*u
    else:
        A0,A1 = x*D+u*l,y*D+v*h
        B0,B1 = -v*D-y*h,-u*D-x*l
        e = D*(y*y+v*v)+2*h*y*v
    safe = 4*e<=3*D*den
    if uniform:
        # Endpoints at X = z_l and the translation speed in z_l.
        plus = y+v if sign==1 else max(y-u,v-x)
        minus = max(y-u,v-x) if sign==1 else y+v
    total = 0
    for j,(net,pos,m3,m4) in enumerate(bands(l,h)):
        X0 = cuts[j]*100
        X1 = cuts[j+1]*100
        Aleft = min(A0*X0,A0*X1)
        Aright = max(A1*X0,A1*X1)
        def mean(k,sgn):
            c,d = (B0,B1) if sgn>0 else (-B1,-B0)
            m = max(-Aleft-c*Z[k]-min(0,c),Aright+d*Z[k]+max(0,d))
            val = (m+den-1)//den
            if not uniform: return val
            num,div = (plus,D+l) if sgn>0 else (minus,D-h)
            if num>div: return 10*Q
            return max(val,(num*(Z[k]+1)+div-1)//div)
        w = mean(2,1)
        total += net*P-pos*(major(3,w,safe)+major(4,w,safe))
        total -= 2*m3*major(3,mean(3,-1),safe)+m4*major(4,mean(4,-1),safe)
    return total

def cover(top,sign,goal):
    stack = [(top,(0,top[1]),(0,top[1]))]
    low = 100*P*P
    count = 0
    while stack:
        tri = stack.pop()
        a,b,c = tri
        if b[0]>=a[1] or c[0]>=b[1] or c[0]>=a[1]: continue
        count += 1
        s = sum(ordered(*abc,sign) for abc in permutations(tri))
        if s>=goal:
            low = min(s,low)
            continue
        k = max(range(3),key=lambda k: tri[k][1]-tri[k][0])
        x,y = tri[k]
        if y==x+1:
            raise ArithmeticError((tri,sign,s/(2*P**2)))
        m = (x+y)//2
        for pair in [(m,y),(x,m)]:
            new = list(tri)
            new[k] = pair
            stack.append(tuple(new))
    print('triangle',top,sign,'boxes',count,'twice lower x P^2',low,flush=True)

if __name__=='__main__':
    assert __debug__
    uniform = sys.argv[1:]==['--uniform']
    assert uniform or len(sys.argv)==1
    rows = run(uniform)
    middle,low,high = (D//10,-60,64) if uniform else (9*D//100,-36,40)
    for s in [1,-1]:
        cover((0,middle),s,low*P**2//100000)
        cover((middle,5*D//8),s,high*P**2//100000)

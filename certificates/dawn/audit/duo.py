"""Integer certificates for two pairs and two unrestricted alternative ranks."""
from itertools import combinations_with_replacement, product

assert __debug__
bins = range(1,8)
inside = range(1,7)
base = [0,60,60,30,30,0,0,0]

def fdp(i,j,x,y):
    ordered = sorted((i,i,j,j,x,y))
    r = max((k for k,b in enumerate(ordered,1) if b<=k), default=0)
    return 120*((i<=r)+(j<=r))//max(1,r)

def charge(i,x):
    return 5*((2*(i==3)-(i<=2))*(x<=3)+2*((i==3)-(i==4))*(x>=5))

def residual(i,j,selected):
    if selected:
        return max(fdp(i,j,x,y)-base[i]-base[j]-charge(i,x)-charge(j,t)
                   for x,y in product(bins,repeat=2) for t in (x,y))
    return max(fdp(i,j,x,y)-base[i]-base[j]
               for x,y in product(bins,repeat=2) if min(x,y)>3 or max(x,y)<=4)

# Each line gives a scale, the coefficients of the all-null excess and
# the joint rectangle, then cumulative and single-cell row differences.
certs = {
    True:[
        (6,0,2,[(1,3,4),(1,4,19),(1,5,34),(1,6,111),(2,3,8),(2,4,38),
            (2,5,68),(2,6,222),(3,2,12),(3,4,33),(3,5,54),(3,6,273),
            (4,3,16),(4,5,24),(4,6,264),(5,4,3),(5,6,132)],[]),
        (1,21,0,[],[(3,1,2),(3,2,2),(3,3,15),(3,4,15),(3,5,10),(3,6,18),
                      (4,4,4),(5,3,8),(5,5,3),(5,6,1)]),
        (1,24,0,[(3,4,2),(3,5,4),(3,6,12)],[(4,4,4),(5,3,2)])],
    False:[
        (1,0,2,[(1,4,2),(1,5,4),(1,6,18),(2,4,8),(2,5,8),(2,6,36),
            (3,4,2),(3,5,12),(3,6,36),(4,5,4),(4,6,44),(5,6,22)],[]),
        (1,21,0,[],[(3,1,12),(3,2,12),(3,3,21),(3,4,21),(3,5,18),
                      (3,6,10),(5,5,3),(5,6,1)]),
        (1,22,0,[(1,6,2),(2,6,4),(3,4,2),(3,5,8),(3,6,16),(4,4,4),(5,6,2)],[])]
}

for selected,rows in certs.items():
    W = {(i,j):residual(i,j,selected) for i,j in product(bins,repeat=2)}
    assert all(W[i,7]==W[7,i]==0 for i in bins)
    assert all(W[i,j]==W[j,i] for i,j in W)
    for kind,(scale,b,c,cum,single) in enumerate(rows):
        assert scale>0 and (b,c)==[(0,2),(21,0),(24 if selected else 22,0)][kind]
        d = {(i,j):0 for i,j in product(inside,repeat=2)}
        for i,j,k in cum:
            assert k>0 and 1<=j<=6
            for l in range(1,j+1):
                d[i,l] += k if kind==0 else -k
                d[i+1,l] -= k if kind==0 else -k
        for i,j,k in single:
            assert k>0 and (kind==1 or (kind==2 and j<=4 and i+j+1<=9))
            d[i+1,j] += k
            d[i,j] -= k
        for i,j in d:
            s = 1-(i<=3)-(j<=3)
            assert d[i,j]+d[j,i]<=scale*(2*b*s-2*c-W[i,j])
        print('PASS designated', selected, 'b', b, 'c', c)

# Compare arbitrary pairs with the uniform average over the four choices
# of one member of each pair. The prices are in units of 1/240.
prices = (120,0,60,60,24,40)
for u,v,a in product(combinations_with_replacement(bins,2),repeat=3):
    ordered = sorted(u+v+a)
    r = max((k for k,b in enumerate(ordered,1) if b<=k), default=0)
    actual = 240*sum(x<=r for x in u+v)//max(1,r)
    average = sum(fdp(i,j,*a) for i,j in product(u,v))
    fees = sum(prices[k-1] for lo,hi in (u,v) for k in range(lo,hi))
    assert actual <= average+fees
print('PASS 21952 pair comparisons')

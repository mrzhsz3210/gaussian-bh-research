"""Integral sectors, one anchored vector and six ordered unknown sectors."""
from itertools import combinations_with_replacement
from functools import lru_cache

@lru_cache(None)
def dist(k,l,h):
    return max(min(abs(x-k),24-abs(x-k)) for x in range(l,h+2))
def solves(k,low,top):
    d=sorted([min(k,24-k)]+[dist(k,l,h)for l,h in zip(low,top)])
    return d[0]<=3 and d[1]<=4 and d[2]<=6 and d[3]<=7 and d[0]+d[4]<=12
def branch(low,top):
    for k in range(24):
        if solves(k,low,top):return k
    width,j=max((v-u,i) for i,(u,v)in enumerate(zip(low,top)))
    assert width>=1
    mid=(low[j]+top[j])//2
    a=branch(low,[min(x,mid)if i<=j else x for i,x in enumerate(top)])
    b=branch([max(x,mid+1)if i>=j else x for i,x in enumerate(low)],top)
    return (j,mid,a,b)
def leaves(q):
    return 1 if type(q)is int else leaves(q[2])+leaves(q[3])
def main():
    tree=branch([0]*6,[23]*6)
    print('leaves',leaves(tree))
    n=0
    for s in combinations_with_replacement(range(24),6):
        a=tree
        while type(a)is not int:
            i,m,x,y=a
            a=x if s[i]<=m else y
        assert solves(a,s,s)
        n+=1
    assert n==475020
    print('PASS all',n,'ordered cells')
if __name__=='__main__':main()


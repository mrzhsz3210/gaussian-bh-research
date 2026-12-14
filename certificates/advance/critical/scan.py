"""Finite outer cover for the unresolved common-cluster case K=6, m=2."""
from itertools import combinations, permutations, product
from pathlib import Path
from functools import lru_cache
from mixed import F, setup, require, g, cap_table, cap_low, cap_high, scale, upper, rows, coeff
from paired4 import inside, outside
from diameter import near, far
from triple import inner, across
from wide4 import low
import numpy as np

# Exact distance grid in units 1/20. Last interval extends to infinity.
bounds = (0,6,12,20,30,44,55,70,90)
edges = list(combinations(range(4),2))
uniform = {
    F(0):near, F(1):far,
    F(1,3):coeff("-3961/10000 -1047/5000 0 0 -5009/10000 -8469/10000 -819/10000 0 -1111/1250 0 0 17851/10000"),
    F(2,3):coeff("-1977/5000 -49/250 -3137/10000 -4109/5000 -531/5000 -3981/5000 0 0 -183/500 0 0 19941/10000"),
    F(4,5):coeff("-3/5 -427/10000 -817/2000 -3549/5000 -2983/10000 -4/5 0 0 0 -1559/10000 0 21/10"),
    F(9,10):coeff("-357/1250 0 -1429/10000 -1187/2000 -4193/5000 -7333/10000 0 0 -1333/10000 0 0 2131/1000"),
}


def boxes():
    # Generate canonical representatives under all 24 permutations.
    reindex = sorted(set(tuple(edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges)
                         for p in permutations(range(4))))
    triangles = [[edges.index(e) for e in combinations(u,2)] for u in combinations(range(4),3)]
    for v in product(range(len(bounds)),repeat=6):
        if v[0]!=min(v) or v[1]>min(v[2:5]):
            continue
        if any(tuple(v[i] for i in order)<v for order in reindex):
            continue
        lo = [bounds[i] for i in v]
        hi = [bounds[i+1] if i+1<len(bounds) else 10**6 for i in v]
        if any(lo[t]>sum(hi[j] for j in row if t!=j) for row in triangles for t in row):
            continue
        if any(lo[t]*lo[5-t]>sum(hi[j]*hi[5-j] for j in range(3) if t!=j) for t in range(3)):
            continue
        yield v


def pair(c):
    pts = [upper(g(c,F(d,20))) for d in bounds]+[0]
    return [max(a,b) for a,b in zip(pts,pts[1:])]


def scan():
    u = {m:pair(c) for m,c in uniform.items()}
    p,q = pair(inside),pair(outside)
    a3,b3 = pair(inner),pair(across)
    low_cut = np.array([low(i) for i in range(91)],dtype=np.int64)
    r = {m:list(map(pair,c)) for m,c in rows.items()}
    a1,psi = cap_table(1,90)
    a2,_ = cap_table(2,90)
    tab,dup = np.array(a1,dtype=np.int64),np.array(a2,dtype=np.int64)
    lower = [cap_low(i) for i in range(91)]
    higher = [cap_high(i) for i in range(46)]

    @lru_cache(None)
    def profile(edge_bins,j):
        d = [bounds[i] for i in edge_bins]
        n = len(d)+1
        out = []
        for k in range(0,47,2):
            x = [k if k==46 else max(k,t-k-2) for t in d]
            x.insert(j,k)
            out.append(x)
        return np.array(out,dtype=np.int64)

    def distances(v,n):
        e = list(combinations(range(n),2))
        return np.vstack([profile(tuple(v[e.index(tuple(sorted((i,j))))] for i in range(n) if i!=j),j)
                          for j in range(n)])

    @lru_cache(None)
    def triple(x,y,z):
        d = distances((x,y,z),3)
        d = np.vstack([d,d])
        t = np.array(psi,dtype=np.int64)[d]
        limit = np.array(lower,dtype=np.int64)[d[:,0]]
        h = len(d)//2
        limit[h:] = 2*scale
        for j in range(3):
            for k in range(0,46,2):
                i = h + j*24 + k//2
                t[i,j] = min(t[i,j],higher[k+1])
        J = np.minimum(dup[d[:,0,None],d[None,:,0]],np.minimum(limit[:,None],limit[None,:]))
        G = sum(np.minimum(tab[d[:,i,None],d[None,:,i]],t[:,i,None]+t[None,:,i]) for i in (1,2))
        return {m:int((J*m.denominator+G*m.numerator).max()) for m in rows}

    def total(v):
        d = distances(v,4)
        d = np.vstack([d,d])
        t = np.array(psi,dtype=np.int64)[d]
        limit = low_cut[d]
        h = len(d)//2
        limit[h:] = scale
        for j in range(4):
            for k in range(0,46,2):
                i = h + j*24 + k//2
                t[i,j] = min(t[i,j],higher[k+1])
        def gain(i):
            return np.minimum(tab[d[:,i,None],d[None,:,i]],
                              np.minimum(t[:,i,None]+t[None,:,i],limit[:,i,None]+limit[None,:,i]))
        return int(sum(gain(i) for i in range(4)).max())

    def check(v):
        # All inequalities are in millionths of normalized FDR.
        if max(v)<5 or min(v)==8:
            return "diameter"
        if any(max(v[i],v[5-i])<2 for i in range(3)):
            return "paired"
        if v[0]<2 and min(v[1:])>=7:
            return "mixed"
        if 4*scale+3*sum(u[0][i] for i in v)<0:
            return "near"
        for h in range(3):
            if 4*scale+3*sum((p if i in (h,5-h) else q)[b] for i,b in enumerate(v))<0:
                return "matching"
        for h in range(4):
            if max(v[k] for k,e in enumerate(edges) if h not in e)<2:
                return "triple"
            if 4*scale+3*sum((b3 if h in e else a3)[v[k]] for k,e in enumerate(edges))<0:
                return "triple"
        G = total(v)
        best = 7*scale
        for m,c in u.items():
            a,b = m.numerator,m.denominator
            margin = 4*scale*(b-a)+3*a*(G-2*scale)+3*b*sum(c[i] for i in v)
            if margin < 0:
                return "single"
            best = min(best,(margin+3*b-1)//(3*b))
        for h,(i,j) in enumerate(edges):
            if v[h]>3:
                continue
            k,l = edges[5-h]
            def edge(t,b):
                return v[edges.index(tuple(sorted((t,b))))]
            groups = [triple(edge(t,k),edge(t,l),v[5-h]) for t in (i,j)]
            for m,(c,s,t) in r.items():
                a,b = m.numerator,m.denominator
                pay = sum(row[m] for row in groups)
                inter = c[v[h]]+s[v[5-h]]+sum(t[v[g]] for g in range(6) if g not in (h,5-h))
                # gain <= pair gain + m*single gains + (1-m)*5/3 + 5/3 + interactions
                margin = 3*pay+2*scale*(4*b-5*a)+6*b*inter
                if margin < 0:
                    return "replicated"
                best = min(best,(margin+6*b-1)//(6*b))
        return best
    out = ["12,13,14,23,24,34,upper_margin_millionths"]
    counts = {}
    maximum = (-1,None)
    for v in boxes():
        label = check(v)
        if type(label) is int:
            out.append(",".join(map(str,(*v,label))))
            maximum = max(maximum,(label,v))
            label = "open"
        counts[label] = counts.get(label,0)+1
    print("classes",sum(counts.values()),sorted(counts.items()))
    print("largest unresolved upper margin",maximum)
    return "\n".join(out)+"\n"


if __name__ == "__main__":
    check = setup(4,0)
    for m,c in uniform.items():
        if 0<m<1:
            check(4,m,{2:c})
    result = scan()
    path = Path(__file__).with_name("open.csv")
    if path.exists():
        require(path.read_text(encoding="ascii")==result,"open.csv differs")
    else:
        path.write_text(result,encoding="ascii")
    print("PASS outer cover")


